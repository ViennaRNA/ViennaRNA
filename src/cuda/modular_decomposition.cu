/*
 *  CUDA kernels and host code for the multibranch (fML) part of the MFE recursion,
 *  and the device memory plan of a chunk
 *
 *  Based on code by W. B. Langdon (2017, 2018)
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#else
/* without config.h the layout of vrna_fold_compound_t differs from the library's */
#error "a .cu file must be compiled with -DHAVE_CONFIG_H (see NVCC_ALL_FLAGS)"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <ctype.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>
#include <unistd.h>
#include <errno.h>

extern "C" {
#include "ViennaRNA/utils/log.h"
#include "ViennaRNA/utils/basic.h"
}
#include "ViennaRNA/utils/strings.h"
#include "ViennaRNA/utils/structures.h"
#include "ViennaRNA/params/default.h"
#include "ViennaRNA/datastructures/basic.h"
#include "ViennaRNA/model.h"
#include "ViennaRNA/params/basic.h"
#include "ViennaRNA/constraints/basic.h"
#include "ViennaRNA/constraints/hard.h"
#include "ViennaRNA/constraints/soft.h"
#include "ViennaRNA/structured_domains.h"
#include "ViennaRNA/fold_compound.h"
#include "ViennaRNA/mfe/global.h"

#ifdef MIN2
#undef MIN2
#endif
#define MIN2(x,y) min(x,y)

#include "cuda_internal.h"

#include "md_dev.h"


#include <stdio.h>

#include <cuda_runtime.h>

/* engine.c: routine diagnostics are suppressed, errors still print */


/* must be a power of two, 32 or greater */
#define BLOCK_SIZE 64


static int md_not_set_up = 1;   /* no chunk is set up */

/*
 *  Device buffers of a chunk. A row buffer holds length + 1 ints per record and is indexed
 *  row_off_H[H] + j; a triangle is column-major and indexed tri_off_H[H] + Indx(i,j).
 */
static int* d_energy_min;   /* row i of fML without the multibranch split */
static int* d_fml_j;        /* the fML triangle, 32-bit */


/*
 *  16-bit fML storage, allocated instead of d_fml_j. A cell is a signed 16-bit offset from
 *  a baseline shared by FML_BLK consecutive cells of one column; FML_INF16 stands for INF.
 *  The baseline is the first finite value packed into its block and never changes, so
 *  offsets already written stay valid.
 */
static short*  d_fml_j16;      /* offsets, laid out as d_fml_j */

static int*    d_fml_b;        /* baselines */
/* colb_off[j]: baseline slots used by columns 1..j-1, one table for all records */
static size_t* d_colb_off;
static size_t* d_base_off_H;   /* start of each record in d_fml_b */
static size_t g_base_total = 0;
static int* d_dml;  /* row i of DMLi */
/* DMLi and the final fML of the previous row, i + 1 */
static int* d_dml1;
static int* d_fml_prev;
/* start of each record in the triangle and in a row buffer */
static size_t* d_tri_off_H;
static size_t* d_row_off_H;
static size_t  g_row_total = 0;   /* ints in a row buffer of the chunk */


/* defined in md_sparse.inc */
static void md_sparse_alloc(const int nfiles, const size_t* row_off_H);
static void md_sparse_free(void);
static void md_sparse_md(const int nfiles, const int i, const int turn, const int* fml_i,
                         const size_t total);
static size_t md_sparse_bytes_per_file(const int length);
static size_t md_sparse_bytes_at_lmax(const int lmax);

/*
 *  tables of the current row, owned by device.cu: size_off_H and side_off_H are prefix sums
 *  over the records of the width of the row from column i + turn + 1 and from column
 *  i + 2 * turn + 3
 */
static const size_t* d_size_off_H = NULL;
static const size_t* d_side_off_H = NULL;

static void
bind_row_tables(const int i) {
  d_size_off_H = vrna_cuda_rowtab_size(i);
  d_side_off_H = vrna_cuda_rowtab_side(i);
}


/*
 *  stream on which the kernels of a row are captured as a CUDA graph. It is a blocking
 *  stream, so work on the default stream completes before the captured kernels run.
 */
static cudaStream_t    graph_stream     = 0;

/* device.cu: the stream the graph is launched on */
extern "C" cudaStream_t vrna_cuda_stream_cell(void);
extern "C" cudaStream_t vrna_cuda_stream_md(void);
extern "C" void         vrna_cuda_stream_md_done(void);

/* stream the kernels of a row are issued on */
#define ISSUE_STREAM graph_stream


/* rows of the fML triangle are staged row-major and written several rows at a time */
#define ROW_BATCH_MAX 5            /* slots of the stage */
static int*       d_fml_stage   = NULL;   /* ROW_BATCH_MAX x row_total ints, row-major */
static int g_stage_n     = 0;      /* rows staged and not yet flushed */
static int g_stage_K     = 0;      /* rows per flush in this chunk, 0 for no staging */

static cudaGraphExec_t graph_exec       = NULL;

/* device.cu: device-to-host copy for backtrack worker w */
void vrna_cuda_d2h_w(void* dst, const void* src, const size_t bytes, const int w);
#define d2h_w vrna_cuda_d2h_w
static int             graph_exec_valid = 0;

PUBLIC void
vrna_cuda_md_setup(const int nfiles, const int length,
         const size_t* tri_off_H, const size_t* row_off_H) {
  if(!md_not_set_up) return;
  /* created once per process, not once per chunk */
  if((graph_stream == 0) && (!vrna_cuda_arena_counting()))
    gpuErrchk( cudaStreamCreate(&graph_stream) );

  DEVICE_ALLOC(&d_tri_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_tri_off_H, tri_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_ALLOC(&d_row_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_row_off_H, row_off_H, (size_t)(nfiles+1)*sizeof(size_t));


  const size_t mem_size_len = row_off_H[nfiles] * sizeof(int);
  const size_t ijsize_len   = tri_off_H[nfiles] * sizeof(int);
  g_row_total = row_off_H[nfiles];

  DEVICE_ALLOC(&d_energy_min, mem_size_len);

  if(!vrna_cuda_fml_int16()) {
    DEVICE_ALLOC(&d_fml_j, ijsize_len);
  } else {
    /* colb_off is built for the longest record; a shorter one indexes a prefix of it */
    int maxlen = 0;
    for(int H=0;H<nfiles;H++) {
      const size_t cells = tri_off_H[H+1]-tri_off_H[H];
      int n = 0; while(((size_t)(n+1)*(n+2))/2 < cells) n++;
      if(n > maxlen) maxlen = n;
    }
    size_t* colb = (size_t*) vrna_alloc((size_t)(maxlen+2)*sizeof(size_t));
    colb[0] = colb[1] = 0;
    for(int j=1;j<=maxlen;j++)
      colb[j+1] = colb[j] + (size_t)((j + FML_BLK - 1)/FML_BLK);
    DEVICE_ALLOC(&d_colb_off, (size_t)(maxlen+2)*sizeof(size_t));
    DEVICE_UPLOAD(d_colb_off, colb, (size_t)(maxlen+2)*sizeof(size_t));

    size_t* boff = (size_t*) vrna_alloc((size_t)(nfiles+1)*sizeof(size_t));
    boff[0] = 0;
    for(int H=0;H<nfiles;H++) {
      const size_t cells = tri_off_H[H+1]-tri_off_H[H];
      int n = 0; while(((size_t)(n+1)*(n+2))/2 < cells) n++;
      boff[H+1] = boff[H] + colb[n+1];
    }
    g_base_total = boff[nfiles];
    DEVICE_ALLOC(&d_base_off_H, (size_t)(nfiles+1)*sizeof(size_t));
    DEVICE_UPLOAD(d_base_off_H, boff, (size_t)(nfiles+1)*sizeof(size_t));
    free(colb); free(boff);

    DEVICE_ALLOC(&d_fml_j16, tri_off_H[nfiles]*sizeof(short));
    DEVICE_ALLOC(&d_fml_b,   g_base_total*sizeof(int));
  }

  DEVICE_ALLOC(&d_dml, mem_size_len);
  DEVICE_ALLOC(&d_dml1, mem_size_len);
  DEVICE_ALLOC(&d_fml_prev, mem_size_len);

  g_stage_n = 0;
  DEVICE_ALLOC(&d_fml_stage, mem_size_len * ROW_BATCH_MAX);

  md_sparse_alloc(nfiles, row_off_H);

  if(vrna_cuda_arena_counting()) return;

  md_not_set_up = 0;
  return;
}

/* free the buffers of the chunk and destroy the graph; graph_stream is kept */
PUBLIC void
vrna_cuda_md_teardown(void) {
  if(md_not_set_up) return;
  md_sparse_free();
  DEVICE_FREE(d_energy_min);
  d_energy_min = NULL;
  /*
   *  free by pointer, not by vrna_cuda_fml_int16(): the setting can change between
   *  allocation and free, and the kernels select their path on these pointers
   */
  if (d_fml_j)      { DEVICE_FREE(d_fml_j);      d_fml_j      = NULL; }
  if (d_fml_j16)    { DEVICE_FREE(d_fml_j16);    d_fml_j16    = NULL; }
  if (d_fml_b)      { DEVICE_FREE(d_fml_b);      d_fml_b      = NULL; }
  if (d_colb_off)   { DEVICE_FREE(d_colb_off);   d_colb_off   = NULL; }
  if (d_base_off_H) { DEVICE_FREE(d_base_off_H); d_base_off_H = NULL; }
  g_base_total = 0;
  DEVICE_FREE(d_dml);
  DEVICE_FREE(d_dml1);
  d_dml = d_dml1 = NULL;
  DEVICE_FREE(d_fml_prev);
  if(d_fml_stage) { DEVICE_FREE(d_fml_stage); d_fml_stage = NULL; }
  g_stage_n = 0;
  DEVICE_FREE(d_tri_off_H);
  DEVICE_FREE(d_row_off_H);
  d_size_off_H = d_side_off_H = NULL;   /* owned by device.cu */
  if(graph_exec_valid) {
    gpuErrchk( cudaGraphExecDestroy(graph_exec) );
    graph_exec_valid = 0;
  }
  md_not_set_up = 1;
}

/* device bytes this file takes for one record of its own length; chunk admission relies on it */
static size_t md_bytes_per_file_mode(const int length, const int i16);

static size_t
modular_decomposition_bytes_per_file(const int length) {
  return md_bytes_per_file_mode(length, vrna_cuda_fml_int16());
}

/*
 * the same for a given fML storage width; with md_bytes_at_lmax() not less than
 * vrna_cuda_md_setup() takes
 */
static size_t
md_bytes_per_file_mode(const int length, const int i16) {
  /* the entries of the record in d_tri_off_H and d_row_off_H */
  const size_t off_bytes    = 2*sizeof(size_t);
  /* four row buffers: d_energy_min, d_dml, d_dml1, d_fml_prev */
  const size_t cells        = (size_t)(length+1)*(length+2)/2;
  /* the stage of the row batch */
  const size_t stage_bytes  = (size_t)(length+1) * sizeof(int) * ROW_BATCH_MAX;
  if(i16) {
    /* the 16-bit triangle and its baselines */
    const size_t mem_size_len = (size_t)(length+1) * sizeof(int) * 4;
    const size_t tri16        = cells * sizeof(short);
    const size_t base_bytes   = ((cells + FML_BLK - 1)/FML_BLK + (size_t)length + 2) * sizeof(int);
    /* the entry in d_base_off_H */
    const size_t colb_bytes   = sizeof(size_t);
    return off_bytes + mem_size_len + tri16 + base_bytes + colb_bytes + stage_bytes
         + md_sparse_bytes_per_file(length);
  }
  const size_t mem_size_len = (size_t)(length+1) * sizeof(int) * 4;
  const size_t ijsize_len   = cells * sizeof(int);
  return off_bytes + mem_size_len + ijsize_len + stage_bytes
       + md_sparse_bytes_per_file(length);
}

/*
 * device bytes this file takes for a chunk, whatever its records: the end entries of
 * the offset tables, and the rounding of the 15 requests of vrna_cuda_md_setup() and
 * md_sparse_alloc(), 18 with 16-bit fML storage, to the arena alignment
 */
static size_t
md_bytes_per_chunk(void) {
  const int i16 = vrna_cuda_fml_int16();
  return (size_t)(i16 ? 3 : 2)*sizeof(size_t) + (size_t)(i16 ? 18 : 15)*vrna_cuda_arena_bytes(1);
}

/* device bytes this file takes once for a chunk whose longest record has length lmax */
static size_t
md_bytes_at_lmax(const int lmax, const int i16) {
  /* d_colb_off, with 16-bit fML storage, and the column tables of the sparse lists */
  return (i16 ? (size_t)(lmax+2)*sizeof(size_t) : 0) + md_sparse_bytes_at_lmax(lmax);
}

/* device bytes one record of the given length takes in all three device files */
PUBLIC size_t
vrna_cuda_bytes_per_record(const int length) {
  return modular_decomposition_bytes_per_file(length)
       + vrna_cuda_int_loop_bytes_per_file(length)
       + vrna_cuda_hp_mb_loop_bytes_per_file(length);
}

/*
 * device bytes a chunk of n records, the longest of length lmax, takes in all three
 * device files on top of vrna_cuda_bytes_per_record() of each record
 */
PUBLIC size_t
vrna_cuda_bytes_per_chunk(const int n, const int lmax) {
  return md_bytes_per_chunk() + md_bytes_at_lmax(lmax, vrna_cuda_fml_int16())
       + vrna_cuda_int_loop_bytes_per_chunk() + vrna_cuda_int_loop_bytes_at_lmax(n, lmax)
       + vrna_cuda_hp_mb_loop_bytes_per_chunk() + vrna_cuda_hp_mb_loop_bytes_at_lmax(n, lmax);
}

#include "vram_plan.inc"

/* per-cell bodies of the kernels below */
#include "md_chain_cells.inc"

/* close row i_row in one launch, see md_close_row_cell() */
__global__ void
md_close_row_kernel(const int nfiles, const int i_row, const int turn,
                    const int* __restrict__ energy_min,
                    const int* __restrict__ dml,
                          int* __restrict__ fml_prev,
                    const size_t* __restrict__ row_off_H,
                    const size_t* __restrict__ size_off_H, const size_t total,
                          int* __restrict__ stage) {   /* slot of the row in the stage */
  md_close_row_cell(nfiles, i_row, turn, energy_min, dml, fml_prev,
                    row_off_H, size_off_H, total,
                    (size_t)blockIdx.x*blockDim.x+threadIdx.x, stage);
}

/*
 *  Write the npend staged rows i_new .. i_new + npend - 1 into the triangle in one pass
 *  over the size range of row i_new, the widest. The decomposition of row r reads fML
 *  rows >= r + turn + 2, and a row is flushed at most K - 1 <= turn + 1 rows after it
 *  closed, so no row is read from the triangle before its flush. With 16-bit storage
 *  each column sets its unset baselines oldest row first, which yields the baselines
 *  that packing row by row yields.
 */
template<int TJ>
__global__ void
md_flush_rows_kernel(const int nfiles, const int turn, const int i_new, const int npend,
                     const int K, const size_t row_total,
                     const int* __restrict__ stage,
                           int* __restrict__ fml_j,
                           short* __restrict__ fml_j16,
                           int* __restrict__ fml_b,
                     const size_t* __restrict__ tri_off_H, const size_t* __restrict__ row_off_H,
                     const size_t* __restrict__ base_off_H, const size_t* __restrict__ colb_off,
                     const size_t* __restrict__ size_off_H, const size_t total)
{
  /*
   *  one block is TJ consecutive columns. The tile is read row by row from the row-major
   *  stage and written column by column, where the rows of a column are adjacent
   *  in the column-major triangle
   */
  __shared__ int    sv[ROW_BATCH_MAX][TJ];
  __shared__ int    sH[TJ], sj[TJ];
  const int    t  = threadIdx.x;
  const size_t m  = (size_t)blockIdx.x * TJ + t;
  int H = -1, j = 0;

  if(m < total) {
    H = flatten_index_to_H(m, size_off_H, nfiles);
    j = (int)((long long)m - (long long)size_off_H[H]) + i_new + turn + 1;
    const size_t o = row_off_H[H];
    for(int q = 0; q < npend; q++) {
      const int r = i_new + q;
      sv[q][t] = (j >= r + turn + 1) ? stage[(size_t)(r % K)*row_total + o + j] : INF;
    }
  }
  sH[t] = H; sj[t] = j;
  __syncthreads();

  if(fml_j16 && H >= 0)
    for(int q = npend - 1; q >= 0; q--) {               /* oldest row first */
      const int r = i_new + q, v = sv[q][t];
      if(j < r + turn + 1 || v == INF) continue;
      const size_t bidx = fml_bidx(base_off_H, colb_off, H, j, r);
      if(fml_b[bidx] == FML_BASE_UNSET) fml_b[bidx] = v;
    }
  __syncthreads();

  for(int k = t; k < TJ * npend; k += TJ) {             /* rows of a column are adjacent */
    const int c = k / npend, q = k % npend;
    const int Hc = sH[c], jc = sj[c], r = i_new + q;
    if(Hc < 0 || jc < r + turn + 1) continue;
    const int v = sv[q][c];
    if(fml_j16) pack_fml_value(v, Hc, r, jc, fml_j16, fml_b, tri_off_H, base_off_H, colb_off);
    else        fml_j[tri_off_H[Hc] + Indx(r, jc)] = v;
  }
}


/* set every cell of a buffer to INF */
__global__ void
init_fML_kernel(const size_t ijsize,
                int* __restrict__ fml_j) {
  const size_t m = (size_t)blockIdx.x*blockDim.x+threadIdx.x;
  if(m>=ijsize) return;
  fml_j[m] = INF;
}

__global__ void
init_fml16_kernel(const size_t ijsize, short* __restrict__ j16) {
  const size_t m = (size_t)blockIdx.x*blockDim.x+threadIdx.x;
  if(m>=ijsize) return;
  j16[m] = FML_INF16;
}

__global__ void
init_base_kernel(const size_t n, int* __restrict__ b) {
  const size_t m = (size_t)blockIdx.x*blockDim.x+threadIdx.x;
  if(m>=n) return;
  b[m] = FML_BASE_UNSET;
}

/* set the fML storage and the row buffers of a chunk to INF */
PUBLIC void
vrna_cuda_init_fML(const int nfiles, const int length,
         const size_t tri_off_H_total, const size_t row_off_H_total) {
  const size_t ijsize = tri_off_H_total;
  const size_t nblocks = (ijsize + BLOCK_SIZE - 1)/BLOCK_SIZE;
  if(!vrna_cuda_fml_int16()) {
    init_fML_kernel<<<nblocks,BLOCK_SIZE>>>(ijsize, d_fml_j);
  } else {
    /* a baseline starts unset; the first finite value packed into its block sets it */
    init_fml16_kernel<<<nblocks,BLOCK_SIZE>>>(ijsize, d_fml_j16);
    const size_t nb = (g_base_total + BLOCK_SIZE - 1)/BLOCK_SIZE;
    if(g_base_total) init_base_kernel<<<nb,BLOCK_SIZE>>>(g_base_total, d_fml_b);
  }
  gpuErrchk( cudaPeekAtLastError() );

  const size_t hsize = row_off_H_total;
  const size_t nblock2 = (hsize + BLOCK_SIZE - 1)/BLOCK_SIZE;
  init_fML_kernel<<<nblock2,BLOCK_SIZE>>>(hsize, d_dml);
  gpuErrchk( cudaPeekAtLastError() );

  /* a record that has not joined the sweep yet must read INF in its first row */
  init_fML_kernel<<<nblock2,BLOCK_SIZE>>>(hsize, d_dml1);
  gpuErrchk( cudaPeekAtLastError() );
  init_fML_kernel<<<nblock2,BLOCK_SIZE>>>(hsize, d_fml_prev);
  gpuErrchk( cudaPeekAtLastError() );

}

/*
 *  DMLi of row i, the best split of fML(i,j) into two multibranch parts. The result stays
 *  on the device in d_dml.
 */
static void
modular_decomposition_cuda(const int nfiles,
                           const int i, const int turn,
                           const size_t* side_off_H) {
  const size_t total = side_off_H[nfiles];

  if(total == 0)
    return;

  bind_row_tables(i);

  /* row i of fML is energy_min from column i + turn + 1 on */
  const int* md_fml_i = (const int*)(d_energy_min + (i+turn+1));

  md_sparse_md(nfiles, i, turn, md_fml_i, total);
  gpuErrchk( cudaPeekAtLastError() );
}

/* hand the row buffers of this file to the kernels of hp_mb_loop.cu */
extern "C" void
vrna_cuda_md_row_buffers(int** dml_out, int** dml1_out, int** fml_prev_out,
               int** energy_min_out) {
  if(dml_out)        *dml_out        = d_dml;
  if(dml1_out)       *dml1_out       = d_dml1;
  if(fml_prev_out)   *fml_prev_out   = d_fml_prev;
  if(energy_min_out) *energy_min_out = d_energy_min;
}

/*
 *  make DMLi of row i the previous row's for row i - 1 by swapping the two buffers:
 *  row i - 1 rewrites every cell of d_dml that is read later, as its side range contains
 *  that of row i and the cells below it are INF in both buffers
 */
extern "C" void
vrna_cuda_md_snapshot_dml(void) {
  int *t = d_dml; d_dml = d_dml1; d_dml1 = t;
  vrna_cuda_stream_md_done();
}

/* copy the fML triangle of record H to the host as ints; j16 selects 16-bit storage */
static void
fml_fetch_decode(int* dst, const size_t tri_lo, const size_t cells, const int H, const int w,
                 const int* j32, const short* j16, const int* fb, const size_t* boff,
                 short** stage, size_t* stage_n) {
  if(!j16) { d2h_w(dst, &j32[tri_lo], cells*sizeof(int), w); return; }

  /* the staging buffer belongs to the caller and grows here */
  if(!*stage || *stage_n < cells) {
    free(*stage);
    *stage_n = 0;
    *stage = (short*)malloc(cells*sizeof(short));   /* a triangle, not zeroed */
    if(!*stage) { vrna_log_error("fML fetch: allocation of %zu shorts failed",
               cells); exit(EXIT_FAILURE); }
    *stage_n = cells;
  }
  short* const h16 = *stage;

  d2h_w(h16, &j16[tri_lo], cells*sizeof(short), w);

  /* baselines of this record */
  size_t base_lo = 0, base_n = 0;
  d2h_w(&base_lo, &boff[H], sizeof(size_t), w);
  { size_t hi; d2h_w(&hi, &boff[H+1], sizeof(size_t), w);
    base_n = hi - base_lo; }
  int* hb = (int*) vrna_alloc((base_n?base_n:1)*sizeof(int));
  if(base_n) d2h_w(hb, &fb[base_lo], base_n*sizeof(int), w);

  /* n from cells == (n+1)(n+2)/2 */
  int n = 0; while(((size_t)(n+1)*(n+2))/2 < cells) n++;
  size_t* colb = (size_t*) vrna_alloc((size_t)(n+2)*sizeof(size_t));
  colb[0] = colb[1] = 0;
  for(int j=1;j<=n;j++) colb[j+1] = colb[j] + (size_t)((j + FML_BLK - 1)/FML_BLK);

  /*
   *  the baseline is loaded once per block of FML_BLK cells. The inner loop terminates
   *  because end is the last index of the block of i, hence end >= i
   */
  for(int j=1;j<=n;j++) {
    const size_t row = (size_t)j*(j-1)/2;
    if(row >= cells) break;
    int hi = j;
    if(row + (size_t)hi >= cells) hi = (int)(cells - row) - 1;
    const int*   b   = hb + colb[j];
    const short* src = h16 + row;
    int*         out = dst + row;
    for(int i=1;i<=hi;) {
      const int blk  = (i-1)/FML_BLK;
      const int base = b[blk];
      int       end  = (blk+1)*FML_BLK;  /* last i sharing this baseline */
      if(end > hi) end = hi;
      for(; i<=end; i++) {
        const short o = src[i];
        out[i] = (o == FML_INF16) ? INF : base + (int)o;
      }
    }
  }
  free(hb); free(colb);
}

/* fetch the fML triangle of record H for backtrack worker w */
extern "C" void
vrna_cuda_fetch_fML(int* dst, const size_t tri_lo, const size_t cells, const int H, const int w,
                 short** stage, size_t* stage_n) {
  fml_fetch_decode(dst, tri_lo, cells, H, w, d_fml_j,
                   vrna_cuda_fml_int16() ? d_fml_j16 : NULL, d_fml_b, d_base_off_H,
                   stage, stage_n);
}

/* launch md_close_row_kernel for row i */
static void
md_close_row(const int nfiles, const int i, const int turn, const size_t* size_off_H)
{
  const size_t total = size_off_H[nfiles];
  if(total == 0) return;
  bind_row_tables(i);
  const int nblocks = (int)((total + BLOCK_SIZE - 1)/BLOCK_SIZE);
  int* stage = d_fml_stage + (size_t)(i % g_stage_K) * g_row_total;
  md_close_row_kernel<<<nblocks,BLOCK_SIZE,0,ISSUE_STREAM>>>(nfiles, i, turn,
      d_energy_min, d_dml, d_fml_prev, d_row_off_H,
      d_size_off_H, total, stage);
  gpuErrchk( cudaPeekAtLastError() );
}

#include "md_sparse.inc"

/*
 *  flush the staged rows, the newest being i_new, on stream s; issued outside the captured
 *  graph, whose topology a periodic node would change
 */
static void
md_flush_rows(const int nfiles, const int i_new, const int turn,
              const size_t* size_off_H, cudaStream_t s)
{
  const int npend = g_stage_n;
  g_stage_n = 0;
  if(npend == 0) return;
  const size_t total = size_off_H[nfiles];
  if(total == 0) return;
  bind_row_tables(i_new);
  const int TJ = 128;                    /* columns per block = threads per block */
  const int nblocks = (int)((total + TJ - 1)/TJ);
  md_flush_rows_kernel<128><<<nblocks,TJ,0,s>>>(nfiles, turn, i_new, npend,
      g_stage_K, g_row_total, d_fml_stage, d_fml_j, d_fml_j16, d_fml_b,
      d_tri_off_H, d_row_off_H, d_base_off_H, d_colb_off, d_size_off_H, total);
  gpuErrchk( cudaPeekAtLastError() );
}

/*
 *  issue the kernels of row i: the decomposition, which reads row i of fML from
 *  energy_min, and md_close_row()
 */
static void
md_row_chain(const int nfiles, const int i, const int turn,
             const size_t* size_off_H, const size_t* side_off_H)
{
  modular_decomposition_cuda(nfiles,i,turn,side_off_H);
  md_close_row(nfiles,i,turn,size_off_H);
  md_sparse_append(nfiles, i, turn, size_off_H);   /* row i is final */
}

/*
 *  Capture the kernels of row i as a CUDA graph and launch it. The graph is captured every
 *  row: a change of i only changes launch parameters, which cudaGraphExecUpdate() patches,
 *  while a change of topology (rows near the diagonal issue fewer kernels) makes the
 *  update fail, and the graph is instantiated again.
 */
extern "C" void
vrna_cuda_md_row(const int nfiles,
                                             const int i, const int turn, const int length,
                                             const size_t* row_off_H,
                                             const size_t* size_off_H,
                                             /* row of each record */
                                             const size_t* side_off_H) {
  bind_row_tables(i);

  /* rows per flush, at most turn + 2, see md_flush_rows_kernel */
  g_stage_K = (ROW_BATCH_MAX > turn + 2) ? turn + 2 : ROW_BATCH_MAX;

  cudaGraph_t graph = NULL;
  gpuErrchk( cudaStreamBeginCapture(graph_stream, cudaStreamCaptureModeThreadLocal) );

  md_row_chain(nfiles,i,turn,size_off_H,side_off_H);

  gpuErrchk( cudaStreamEndCapture(graph_stream, &graph) );

  if(graph_exec_valid) {
    cudaGraphExecUpdateResultInfo update_result;
    const cudaError_t update_error = cudaGraphExecUpdate(graph_exec, graph, &update_result);
    if(update_error != cudaSuccess) {
      /* the topology changed: clear the error and instantiate again */
      cudaGetLastError();
      gpuErrchk( cudaGraphExecDestroy(graph_exec) );
      graph_exec_valid = 0;
    }
  }
  if(!graph_exec_valid) {
    gpuErrchk( cudaGraphInstantiate(&graph_exec, graph, 0) );
    graph_exec_valid = 1;
  }

  gpuErrchk( cudaGraphDestroy(graph) );


  {
  cudaStream_t launch_stream = vrna_cuda_stream_md();
  gpuErrchk( cudaGraphLaunch(graph_exec, launch_stream) );
  /* same stream, so after the close of this row; every K rows and at the last row */
  if(++g_stage_n == g_stage_K || i == 1)
    md_flush_rows(nfiles, i, turn, size_off_H, launch_stream);
  /* no host sync: a fault in the graph surfaces at the next synchronisation */
  }
}
