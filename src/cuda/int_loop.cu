/*
 *  Interior loops of the MFE recursion on the device: the device buffers, their set-up
 *  and the kernels that compute the interior-loop contribution of one row of c
 *
 *  Based on code by W. B. Langdon (2017, 2018)
 */



#ifdef HAVE_CONFIG_H
#include "config.h"
#else
/* without config.h the layout of vrna_fold_compound_t may differ from the library's */
#error "a .cu file must be compiled with -DHAVE_CONFIG_H (see NVCC_ALL_FLAGS)"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <ctype.h>
#include <string.h>
#include <vector>
extern "C" {
#include "ViennaRNA/utils/log.h"
#include "ViennaRNA/utils/basic.h"
}
#include "ViennaRNA/datastructures/basic.h"
#include "ViennaRNA/model.h"
#include "ViennaRNA/utils/strings.h"
#include "ViennaRNA/utils/structures.h"
#include "ViennaRNA/constraints/basic.h"
#include "ViennaRNA/constraints/hard.h"
#include "ViennaRNA/constraints/soft.h"
#include "ViennaRNA/structured_domains.h"
#include "ViennaRNA/fold_compound.h"
#include "ViennaRNA/params/default.h"   /* MAX_NINIO */

/* use the device's min() and max() */
#undef MIN2
#define MIN2(x,y) min(x,y)
#undef MAX2
#define MAX2(x,y) max(x,y)
#include           "int_loop_energy.h"

#include "cuda_internal.h"

/* non-zero if the diagnostics on stderr are to be left out */


/* min_loop_size of the model details; vrna_cuda_engine_supports() declines any other */
#define turn TURN

/* the ring of c rows and the lanes of a warp hold MAXLOOP + 1 entries */
#if MAXLOOP > 31
#error "the interior loop kernels require MAXLOOP <= 31"
#endif


static int il_not_set_up = 1;  /* 0 while the per-batch buffers exist */

#include "int_loop_dev.h"


static cuda_param_t* d_param;
static char*         d_pair;  /* [NBPAIRS+1][NBPAIRS+1] */
extern "C" cudaStream_t vrna_cuda_stream_cell(void);
extern "C" cudaStream_t vrna_cuda_stream_hp(void);

static unsigned int* d_hccc;  /* one bit per Indx(i,j), see Hc() */

static unsigned int* d_S;    /* sequences, see unpack() */
static int*          d_c;  /* c, record H at tri_off_H[H] + Indx(i,j) */
static int*          d_energy_min2;  /* interior-loop minimum of the current row */
static int*          d_new_e;  /* c of the current row */
/*
 *  The last 32 rows of c, row p in slot p & 31, each slot laid out as a row buffer.
 *  g_c_pend rows, the newest being g_c_pend_i, are in the ring only.
 */
static int*   d_c_ring    = NULL;
static int    g_c_pend    = 0;
static int    g_c_pend_i  = 0;
static size_t*       d_tri_off_H;  /* start of each triangle in d_c */
static size_t*       d_row_off_H;  /* start of each record in a row buffer */
static size_t        g_row_total = 0;  /* length of a row buffer */
static size_t*       d_hc_off_H;  /* start of each block in d_hccc */
/* the row tables of the current row, see bind_row_tables() */
static const size_t* d_size_off_H = NULL;

#define BLOCK_SIZE 512


/* prefill matrices with init contributions */
__global__ void
init_c_kernel(const size_t ijsize,
                 int* __restrict__ c_tri) {
  const size_t m = (size_t)blockIdx.x*blockDim.x+threadIdx.x;
  if(m>=ijsize) return;
  c_tri[m] = INF;
}

PUBLIC void
init_c(const size_t ijsize) {
  const size_t nblocks = (ijsize + BLOCK_SIZE - 1)/BLOCK_SIZE;
  init_c_kernel<<<nblocks,BLOCK_SIZE>>>(ijsize, d_c);
  gpuErrchk( cudaPeekAtLastError() );
}

/* copy the fields of P that the kernels read */
void il_param_fill(cuda_param_t *H, const vrna_param_t *P){
  memcpy(H->stack,        P->stack,        (NBPAIRS+1)*(NBPAIRS+1)*sizeof(int));
  H->ninio2     =         P->ninio[2];
  H->lxc        =  (float)P->lxc;
  H->TerminalAU =         P->TerminalAU;
  memcpy(H->bulge,        P->bulge,        (MAXLOOP+1)*sizeof(int));
  memcpy(H->internal_loop,P->internal_loop,(MAXLOOP+1)*sizeof(int));
  memcpy(H->mismatchI,    P->mismatchI,    (NBPAIRS+1)*5*5*sizeof(int));
  memcpy(H->mismatch1nI,  P->mismatch1nI,  (NBPAIRS+1)*5*5*sizeof(int));
  memcpy(H->mismatch23I,  P->mismatch23I,  (NBPAIRS+1)*5*5*sizeof(int));
  memcpy(H->int11,        P->int11,        (NBPAIRS+1)*(NBPAIRS+1)*5*5*sizeof(int));
  memcpy(H->int21,        P->int21,        (NBPAIRS+1)*(NBPAIRS+1)*5*5*5*sizeof(int));
  memcpy(H->int22,        P->int22,        (NBPAIRS+1)*(NBPAIRS+1)*5*5*5*5*sizeof(int));
  H->max_ninio  =         MAX_NINIO;   /* the library's global, which a parameter file may change */
  memcpy(H->rtype,        P->model_details.rtype, 8*sizeof(int));
  H->noGUclosure =        P->model_details.noGUclosure;
  H->dangles     =        P->model_details.dangles;
}

void load_param(const vrna_param_t *P){
  cuda_param_t* H = (cuda_param_t*) vrna_alloc(sizeof(cuda_param_s));

  /* the 16 bit encoding of fML depends on the most negative stacking energy loaded */
  {
    int worst = 0;   /* most negative entry, unset ones ignored */
    for(int a=0; a<=NBPAIRS; a++)
      for(int b=0; b<=NBPAIRS; b++) {
        const int v = P->stack[a][b];
        if(v < worst && v > -INF/2) worst = v;
      }
    vrna_cuda_fml_int16_vet_params(worst, FML_BLK);
  }
  il_param_fill(H, P);

  DEVICE_UPLOAD(d_param, H, sizeof(cuda_param_s));

  free(H);
}

#define bitsperint (8*sizeof(unsigned int))

/* padded, so that decode_column() may read past the end of a triangle */
#define Hc_ints(length) (((length*(length+1))/2+2 + (MAXLOOP+1)*(MAXLOOP+2)/2 + \
                          bitsperint - 1)/bitsperint)

#define SLOT_ALLOC(pp, sz) DEVICE_ALLOC(pp, sz)

static void ly_alloc(const int nfiles, const size_t* row_off_H);
static void ly_free(void);

PUBLIC void
vrna_cuda_int_loop_setup(const int nfiles, vrna_fold_compound_t **VC, const int turn_,
                         const int length,
          const size_t* tri_off_H, const size_t* row_off_H) {  /* nfiles + 1 entries each */
  if(!il_not_set_up) return;

  SLOT_ALLOC(&d_tri_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_tri_off_H, tri_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  SLOT_ALLOC(&d_row_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_row_off_H, row_off_H, (size_t)(nfiles+1)*sizeof(size_t));

  {
    SLOT_ALLOC(&d_param, sizeof(cuda_param_s));
    const size_t pair_size = (NBPAIRS+1)*(NBPAIRS+1)*sizeof(char);
    SLOT_ALLOC(&d_pair, pair_size);
  }
  {
    load_param(VC[0]->params);

    char pair_[NBPAIRS+1][NBPAIRS+1];
    const vrna_md_t *md = &(VC[0]->params->model_details);
    for(int x=0;x<=NBPAIRS;x++)
      for(int y=0;y<=NBPAIRS;y++)
        pair_[x][y] = md->pair[x][y];
    const size_t pair_size = (NBPAIRS+1)*(NBPAIRS+1)*sizeof(char);
    DEVICE_UPLOAD(d_pair,pair_,pair_size);
  }

  std::vector<size_t> hc_off_v(nfiles + 1);
  size_t *hc_off_H = hc_off_v.data();
  hc_off_H[0] = 0;
  for(int H=0;H<nfiles;H++) hc_off_H[H+1] = hc_off_H[H] + Hc_ints((size_t)VC[H]->length);
  SLOT_ALLOC(&d_hc_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_hc_off_H, hc_off_H, (size_t)(nfiles+1)*sizeof(size_t));


  size_t size = hc_off_H[nfiles]*sizeof(unsigned int);
  SLOT_ALLOC(&d_hccc, size);
  /*
   *  the mask follows from the sequence and is packed on the device, by
   *  hp_mb_loop.cu, which does not write the padding of a block: it is zeroed here
   */
  if(!vrna_cuda_arena_counting())
    gpuErrchk( cudaMemset(d_hccc, 0, hc_off_H[nfiles]*sizeof(unsigned int)) );

  /* record H owns the words [H * S_STRIDE, (H + 1) * S_STRIDE), see unpack() */
  size = (size_t)nfiles * S_STRIDE(length) * sizeof(unsigned int);
  SLOT_ALLOC(&d_S, size);
  unsigned int* buff = (unsigned int*) vrna_alloc(size);
  {
    const int len  = (length+2);
    const int W10  = S_STRIDE(length);
    for(int H=0;H<nfiles;H++){
      for(int w=0;w<W10;w++){
        unsigned int word = 0;

        for(int t=0;t<10;t++){
          const int i = w*10 + t;
          /* positions past the length of a record are not read by any cell */
          const unsigned int sc = ((i < len) && (i <= (int)VC[H]->length+1))
                                ? VC[H]->sequence_encoding[i] : 0;

          word |= (sc << (t*3));
        }
        buff[(size_t)H*W10 + w] = word;
      }
    }
  }
  DEVICE_UPLOAD(d_S,buff,size);
  free(buff);

  { const size_t c_elems = tri_off_H[nfiles];  /* sum of the triangle sizes */
    size = c_elems*sizeof(int);
    SLOT_ALLOC(&d_c, size);
    if(!vrna_cuda_arena_counting())
      init_c(c_elems);
  }

  g_row_total = row_off_H[nfiles];

  size = g_row_total*sizeof(int);
  SLOT_ALLOC(&d_new_e, size);

  SLOT_ALLOC(&d_energy_min2, g_row_total*sizeof(int));

  /* the c ring starts as INF, as the triangle does */
  {
    g_c_pend = 0;
    const size_t n = (size_t)32 * g_row_total;
    DEVICE_ALLOC(&d_c_ring, n*sizeof(int));
    if(!vrna_cuda_arena_counting()) {
      init_c_kernel<<<(unsigned int)((n + BLOCK_SIZE - 1)/BLOCK_SIZE),BLOCK_SIZE>>>(n, d_c_ring);
      gpuErrchk( cudaPeekAtLastError() );
      /* the fill is on the default stream, the writers of the ring on the cell stream */
      gpuErrchk( cudaDeviceSynchronize() );
    }
  }
  ly_alloc(nfiles, row_off_H);   /* the carried table and its e ring */
  if(vrna_cuda_arena_counting()) return;

  il_not_set_up = 0;
}

/* release the buffers of the chunk */
PUBLIC void
vrna_cuda_int_loop_teardown(void) {
  if(il_not_set_up) return;
  ly_free();
  DEVICE_FREE(d_hccc);
  DEVICE_FREE(d_S);
  DEVICE_FREE(d_c);
  DEVICE_FREE(d_new_e);
  DEVICE_FREE(d_energy_min2);
  if(d_c_ring) { DEVICE_FREE(d_c_ring); d_c_ring = NULL; }
  DEVICE_FREE(d_tri_off_H);
  DEVICE_FREE(d_row_off_H);
  DEVICE_FREE(d_hc_off_H);
  DEVICE_FREE(d_param);
  DEVICE_FREE(d_pair);
  d_size_off_H = NULL;   /* owned by the row tables */
  il_not_set_up = 1;
}

/* bytes of device memory that one more sequence of the given length needs here */
PUBLIC size_t
vrna_cuda_int_loop_bytes_per_file(const int length) {
  /* the entries of the record in d_tri_off_H, d_row_off_H and d_hc_off_H */
  const size_t off_bytes          = 3*sizeof(size_t);
  const size_t hccc_bytes         = Hc_ints(length)*sizeof(unsigned int);
  const size_t c_bytes         = (size_t)(length+1)*(length+2)/2*sizeof(int);
  const size_t new_e_bytes        = (size_t)(length+1)*sizeof(int);
  const size_t energy_min2_bytes  = (size_t)(length+1)*sizeof(int);
  const size_t c_ring_bytes       = (size_t)32*(length+1)*sizeof(int);
  /* two row buffers of MAXLOOP - 5 planes, and a ring of 32 rows */
  const size_t ly_bytes           = (size_t)2*(MAXLOOP - 5)*(length+1)*sizeof(int);
  const size_t ly_e_bytes         = (size_t)32*(length+1)*sizeof(int);
  return off_bytes + hccc_bytes + c_bytes + new_e_bytes + energy_min2_bytes +
      c_ring_bytes + ly_bytes + ly_e_bytes;
}

/* bytes of device memory this file needs for n records whose longest has length lmax: d_S */
PUBLIC size_t
vrna_cuda_int_loop_bytes_at_lmax(const int n, const int lmax) {
  return (size_t)n*S_STRIDE(lmax)*sizeof(unsigned int);
}

/*
 *  bytes of device memory this file needs for a chunk, whatever its records: the energy
 *  parameters, the pair table, the end entries of the three offset tables, and the
 *  rounding of the other 12 requests of vrna_cuda_int_loop_setup() to the arena alignment
 */
PUBLIC size_t
vrna_cuda_int_loop_bytes_per_chunk(void) {
  return vrna_cuda_arena_bytes(sizeof(cuda_param_s))
       + vrna_cuda_arena_bytes((NBPAIRS+1)*(NBPAIRS+1)*sizeof(char))
       + 3*sizeof(size_t)
       + 12*vrna_cuda_arena_bytes(1);
}


/* device to host copy for backtrack worker w */
void vrna_cuda_d2h_w(void* dst, const void* src, const size_t bytes, const int w);
#define d2h_w vrna_cuda_d2h_w

extern "C" void
vrna_cuda_fetch_c(int* dst, const size_t tri_lo, const size_t cells, const int w) {
  d2h_w(dst, &d_c[tri_lo], cells*sizeof(int), w);
}

/* the hard-constraint mask and its offsets, for the kernel in hp_mb_loop.cu that fills it */
extern "C" void
vrna_cuda_int_loop_hccc_buffers(unsigned int** d_out, const size_t** off_out) {
  *d_out   = d_hccc;
  *off_out = d_hc_off_H;
}

/* the two row buffers, valid from vrna_cuda_int_loop_setup() to vrna_cuda_int_loop_teardown() */
extern "C" void
vrna_cuda_int_loop_row_buffers(int** energy_min2_out, int** new_e_out) {
  if(energy_min2_out) *energy_min2_out = d_energy_min2;
  if(new_e_out)       *new_e_out       = d_new_e;
}

/* point d_size_off_H at the table of row i */
static void
bind_row_tables(const int i) {
  d_size_off_H = vrna_cuda_rowtab_size(i);
}

/*
 *  The c ring. A finished row of c is stored in a ring of 32 rows and written to the
 *  triangle C_FLUSH_ROWS rows at a time, where the pending rows of a column are
 *  contiguous (Indx(i,j) = j(j-1)/2 + i). The interior loops of row i read c rows
 *  i+1..i+31, which have distinct slots, from the ring and not from the triangle. A slot
 *  is reused after 32 rows and at most 32 rows are pending, so on the cell stream every
 *  flush precedes the overwrite of its rows.
 */

#define C_FLUSH_ROWS 16   /* rows per flush, 1..32 */


/* row i of c into ring slot i & 31, over the size range of the row; the rest stays INF */
__global__ void
c_ring_store_kernel(const int nfiles, const int i,
                    const int* __restrict__ new_e, int* __restrict__ ring, const size_t stride,
                    const size_t* __restrict__ row_off_H, const size_t* __restrict__ size_off_H,
                    const size_t total)
{
  const size_t m = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
  if(m >= total) return;
  const int    H = flatten_index_to_H(m, size_off_H, nfiles);
  const size_t o = row_off_H[H] + (m - size_off_H[H]) + (size_t)(i + turn + 1);
  ring[(size_t)(i & 31)*stride + o] = new_e[o];
}

/*
 *  Rows i_new..i_new+npend-1 from the ring into the triangle. A block is TJ consecutive
 *  columns of row i_new, the widest pending row; it reads the tile row by row and writes
 *  it column by column. The extra column of sv keeps the column-wise reads off a single
 *  bank of shared memory.
 */
template<int TJ>
__global__ void
c_flush_rows_kernel(const int nfiles, const int i_new, const int npend,
                    const int* __restrict__ ring, const size_t stride,
                    int* __restrict__ c_tri,
                    const size_t* __restrict__ tri_off_H, const size_t* __restrict__ row_off_H,
                    const size_t* __restrict__ size_off_H, const size_t total)
{
  __shared__ int sv[32][TJ + 1];
  __shared__ int sH[TJ], sj[TJ];
  const int    t = threadIdx.x;
  const size_t m = (size_t)blockIdx.x * TJ + t;
  int H = -1, j = 0;

  if(m < total) {
    H = flatten_index_to_H(m, size_off_H, nfiles);
    j = (int)(m - size_off_H[H]) + i_new + turn + 1;
    const size_t o = row_off_H[H] + j;
    for(int q = 0; q < npend; q++)
      sv[q][t] = ring[(size_t)((i_new + q) & 31)*stride + o];
  }
  sH[t] = H; sj[t] = j;
  __syncthreads();

  for(int k = t; k < TJ * npend; k += TJ) {             /* row fastest: contiguous per column */
    const int c = k / npend, q = k % npend;
    const int Hc = sH[c], jc = sj[c], r = i_new + q;
    if(Hc < 0 || jc < r + turn + 1) continue;           /* row r has no column jc */
    c_tri[tri_off_H[Hc] + Indx(r, jc)] = sv[q][c];
  }
}

/* flush the pending rows on the cell stream, which also carries the writes to the ring */
static void
c_ring_flush(const int nfiles)
{
  const int npend = g_c_pend, i_new = g_c_pend_i;
  g_c_pend = 0;
  if(npend == 0) return;
  const size_t total = vrna_cuda_rowtab_size_host(i_new)[nfiles];
  if(total == 0) return;
  bind_row_tables(i_new);
  const int TJ = 128;
  c_flush_rows_kernel<128><<<(unsigned int)((total + TJ - 1)/TJ),TJ,0,vrna_cuda_stream_cell()>>>(
      nfiles, i_new, npend, d_c_ring, g_row_total, d_c, d_tri_off_H, d_row_off_H,
      d_size_off_H, total);
  gpuErrchk( cudaPeekAtLastError() );
}

/* at the end of a sweep: write the rows that are in the ring only to the triangle */
extern "C" void
vrna_cuda_c_ring_end(const int nfiles)
{
  c_ring_flush(nfiles);
}

PUBLIC void
vrna_cuda_load_c(const int nfiles,
          const int i, const int turn_, const int length,
          const size_t* size_off_H) {   /* nfiles + 1 entries */
  const size_t total = size_off_H[nfiles];
  if(total==0) return;

  /* one flush covers consecutive rows only */
  if(g_c_pend > 0 && i != g_c_pend_i - 1) c_ring_flush(nfiles);
  bind_row_tables(i);
  c_ring_store_kernel<<<(unsigned int)((total + 255)/256),256,0,vrna_cuda_stream_cell()>>>(
      nfiles, i, d_new_e, d_c_ring, g_row_total, d_row_off_H, d_size_off_H, total);
  gpuErrchk( cudaPeekAtLastError() );
  g_c_pend++; g_c_pend_i = i;
  if(g_c_pend >= C_FLUSH_ROWS) c_ring_flush(nfiles);
  /* signal that row i of c is written */
  vrna_cuda_stream_cell_done();
}


#undef BLOCK_SIZE
#define BLOCK_SIZE 32


#include "nth_bit.h"


#include "int_loop_cell.inc"

__global__ void
int_loop_warp_kernel(const int nfiles, const int i_row, const int length,
                const int TerminalAU, const int ninio2,
                const cuda_param_t* __restrict__ P, const float lxc,
                const char* __restrict__ pair_,
                const unsigned int* __restrict__ S,
                const unsigned int* __restrict__ hccc,
                const size_t* __restrict__ row_off_H,
                const size_t* __restrict__ hc_off_H,
                const size_t* __restrict__ size_off_H,
                      int* __restrict__ energy_min,
                /* the c ring and the size of one slot */
                const int* __restrict__ c_ring,
                const size_t c_ring_stride,
                /* consecutive cells per warp, 1..32 */
                const int G,
                /* planes of G for this row and row_total, see int_loop_lyngso.inc */
                const int* __restrict__ ly_G, const size_t ly_rt) {
  /* one warp per block: blockIdx.x numbers the warp */
  const int lane = (int)(threadIdx.x & 31u);

  /*
   *  A warp owns G consecutive cells. Lane l < G tests the hard constraint of cell l and,
   *  if the cell cannot pair, stores the INF the cell function would store. The warp then
   *  runs the cell function on the other cells in ascending order; todo comes from a
   *  ballot, so the loop is the same in every lane.
   */
  if(G > 1) {
    const size_t base = (size_t)blockIdx.x * (size_t)G;
    const size_t lim  = size_off_H[nfiles];
    if(base >= lim) return;

    const size_t mine  = base + (size_t)lane;
    int          myH   = 0;
    size_t       myloc = mine;
    bool         live  = false;
    if(lane < G && mine < lim) {
      /* the G cells may belong to different records */
      myH = flatten_index_to_H(mine, size_off_H, nfiles); myloc = mine - size_off_H[myH];
      const int i = i_row;
      const int j = (int)myloc + i + turn + 1;
      live = Hc(Indx(i,j), &hccc[hc_off_H[myH]]);
      if(!live)
        energy_min[row_off_H[myH]+j] = INF;
    }
    unsigned int todo = __ballot_sync(0xffffffffu, live);
    while(todo) {
      const int src = __ffs(todo) - 1;
      todo &= todo - 1u;
      const int    H     = __shfl_sync(0xffffffffu, myH, src);
      const size_t local = (size_t)__shfl_sync(0xffffffffu, (unsigned long long)myloc, src);
      c_ring_reader rr;
      rr.base   = c_ring + row_off_H[H];
      rr.stride = c_ring_stride;
      int_loop_warp_cell_r(nfiles, i_row, length, TerminalAU, ninio2, P, lxc,
                           pair_, S, hccc, rr, row_off_H, hc_off_H,
                           size_off_H, energy_min, H, local, lane, ly_G, ly_rt);
    }
    return;
  }

  /* every lane shares the cell, so the whole warp returns */
  const size_t cell = (size_t)blockIdx.x;
  if(cell >= size_off_H[nfiles]) return;
  const int    H     = flatten_index_to_H(cell, size_off_H, nfiles);
  const size_t local = cell - size_off_H[H];             /* cell within record H */

  c_ring_reader rr;
  rr.base   = c_ring + row_off_H[H];
  rr.stride = c_ring_stride;
  int_loop_warp_cell_r(nfiles, i_row, length, TerminalAU, ninio2, P, lxc,
                       pair_, S, hccc, rr, row_off_H, hc_off_H,
                       size_off_H, energy_min, H, local, lane, ly_G, ly_rt);
}

#define IL_CPW_AUTO_MAX 4      /* largest number of cells per warp */

/*
 *  Cells per warp for a row of the given number of cells: the largest power of two up to
 *  IL_CPW_AUTO_MAX that leaves IL_CPW_WARPS_PER_SM warps for each multiprocessor
 */
#define IL_CPW_WARPS_PER_SM    128
static int
int_loop_cpw_for(const size_t cells)
{
  static size_t floor_warps = 0;
  if (!floor_warps) {
    int dev = 0, sms = 0;
    if ((cudaGetDevice(&dev) != cudaSuccess) ||
        (cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, dev) != cudaSuccess)) {
      cudaGetLastError();
      sms = 0;   /* one multiprocessor is assumed */
    }
    floor_warps = (size_t)(sms > 0 ? sms : 1) * IL_CPW_WARPS_PER_SM;
  }
  int G = 1;
  while (G < IL_CPW_AUTO_MAX && cells / (size_t)(2 * G) >= floor_warps) G *= 2;
  return G;
}

#define INT_LOOP_WARP_BLOCK_SIZE 32   /* required by the kernel: blockIdx.x is the warp */


#include "int_loop_lyngso.inc"

/* launch the interior loop kernels for row i */
PUBLIC void
vrna_cuda_int_loop_i(const int nfiles,
           vrna_fold_compound_t **VC,
           const int i, const int turn_, const int length,
           const size_t* size_off_H) {  /* nfiles + 1 entries */
  const vrna_param_t *P = VC[0]->params;

  const size_t flat_nblocks = size_off_H[nfiles];
  if(flat_nblocks==0) return;

  bind_row_tables(i);
  ly_eval_row(nfiles, i, length);   /* this row of G, before the cells read it */

  {
    /* the grid counts warps, each owning il_G consecutive cells */
    const int    il_G = int_loop_cpw_for(flat_nblocks);
    const size_t nb   = (flat_nblocks + (size_t)il_G - 1)/(size_t)il_G;
    if(nb > 2147483647u) {
      vrna_log_error("interior loops: %zu blocks exceed the grid of a kernel", nb);
      exit(EXIT_FAILURE);
    }
    const dim3   grid((unsigned int)nb);
    /* direct loops are enumerated, generic ones come from the carried table */
    int_loop_warp_kernel<<<grid, INT_LOOP_WARP_BLOCK_SIZE, 0, vrna_cuda_stream_cell()>>>(
        nfiles, i, length, P->TerminalAU, P->ninio[2], d_param, P->lxc,
        d_pair, d_S, d_hccc, d_row_off_H, d_hc_off_H,
        d_size_off_H, d_energy_min2, d_c_ring, g_row_total, il_G,
        (const int*)d_ly_G[i & 1], g_row_total);
  }

  gpuErrchk( cudaPeekAtLastError() );
}
#undef bitsperint

/* restore the macros of the library */
#undef MIN2
#define MIN2(A, B)      ((A) < (B) ? (A) : (B))
#undef MAX2
#define MAX2(A, B)      ((A) > (B) ? (A) : (B))
#undef turn
