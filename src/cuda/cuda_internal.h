/*
 *  CUDA MFE backend: internal declarations shared by the C and CUDA sources
 *
 *  Based on code by W. B. Langdon (2017, 2018)
 */

#ifndef VRNA_CUDA_INTERNAL_H
#define VRNA_CUDA_INTERNAL_H

#include <stddef.h>
#include <stdio.h>

#include "ViennaRNA/fold_compound.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 *  Record a failed CUDA call: the first is reported, the chunk being processed is
 *  declined, and the device is not used again by this process
 */
void
vrna_cuda_fail(const char *where,
               const char *error);


int
vrna_cuda_failed(void);


void
vrna_cuda_init_fML(const int nfiles,const int length,
         const size_t tri_off_H_total, const size_t row_off_H_total);

/* row i of fML: load, modular decomposition and minimum, captured as one CUDA graph */
void
vrna_cuda_md_row(const int nfiles,
                                             const int i, const int turn, const int length,
                                             const size_t* row_off_H,
                                             const size_t* size_off_H,
                                             const size_t* side_off_H);

void
vrna_cuda_md_setup(const int nfiles, const int length,
         const size_t* tri_off_H, const size_t* row_off_H);

void
vrna_cuda_int_loop_setup(const int nfiles, vrna_fold_compound_t **VC, const int turn_,
                         const int length,
          const size_t* tri_off_H, const size_t* row_off_H);

void
vrna_cuda_hp_mb_setup(const int nfiles, vrna_fold_compound_t **VC, const int turn_,
                      const int length,
          const size_t* row_off_H);

/* free the buffers of the matching vrna_cuda_md_setup*(), so that the next chunk reallocates */
void
vrna_cuda_md_teardown(void);

void
vrna_cuda_int_loop_teardown(void);

void
vrna_cuda_hp_mb_teardown(void);

/* device bytes a file needs for one more record of the given length */
size_t
vrna_cuda_int_loop_bytes_per_file(const int length);

size_t
vrna_cuda_hp_mb_loop_bytes_per_file(const int length);

size_t
vrna_cuda_int_loop_bytes_per_chunk(void);

size_t
vrna_cuda_hp_mb_loop_bytes_per_chunk(void);

size_t
vrna_cuda_int_loop_bytes_at_lmax(const int n, const int lmax);

size_t
vrna_cuda_hp_mb_loop_bytes_at_lmax(const int n, const int lmax);

/*
 * The size formula: a chunk of n records, the longest of length lmax, takes
 * vrna_cuda_bytes_per_chunk(n, lmax) bytes of device memory plus vrna_cuda_bytes_per_record()
 * for each record, computed from the sequence lengths. The first part holds the parameter
 * tables, the rounding of the requests, and the tables sized for the longest record, once
 * or for each record; the second the tables sized for the record's own length.
 * vrna_cuda_usable_bytes() is the free device memory less a safety margin.
 */
size_t
vrna_cuda_bytes_per_record(const int length);

size_t
vrna_cuda_bytes_per_chunk(const int n, const int lmax);

size_t
vrna_cuda_usable_bytes(void);

/* the free limit alone, and the warning for a record folded alone over the budget */
size_t
vrna_cuda_usable_bytes_soft(void);

void
vrna_cuda_vram_over_budget(const size_t need, const size_t allowed);

void
vrna_cuda_vram_launched(void);

/* whether a record joins the chunk built so far */
int
vrna_cuda_vram_admits(const int n, const size_t bytes, const int lmax,
                    const unsigned long long cells, const int length, const size_t usable);

/* hairpin, multibranch and 3' extension energies of row i, all j, all records */
void
vrna_cuda_hp_mb_3p_i(const int nfiles, vrna_fold_compound_t **VC,
           const int i, const int turn, const int length,
           const size_t* size_off_H);

void
vrna_cuda_load_c(const int nfiles,
          const int i, const int turn, const int length,
          const size_t* size_off_H);

void
vrna_cuda_int_loop_i(const int nfiles,
           vrna_fold_compound_t **VC,
           const int i, const int turn, const int length,
           const size_t* size_off_H);


/*
 *  A batch is split into chunks that fit into device memory: at most this number of
 *  matrix cells, n(n+1)/2 per sequence, and this fraction of the free device memory
 */
#define VRNA_CUDA_CHUNK_CELLS 753000000ull
#define VRNA_CUDA_VRAM_MARGIN 0.85

/*
 * returns 0 if the device memory of the chunk cannot be allocated or a CUDA call fails;
 * the fold compounds then hold matrices for the host recursions
 */
int
vrna_cuda_chunk_mfe(const int nfiles,
        vrna_fold_compound_t** VC,
        char** Structure,
        float* EN);

/*
 * row_off_H[] and tri_off_H[] (nfiles + 1 entries each) are exclusive prefix sums over
 * the records: the row data and the triangle data of record H start there
 */

/* fetches of a backtrack worker on the transfer stream of worker w */
void  vrna_cuda_fetch_c(int* dst, const size_t tri_lo, const size_t cells, const int w);
/*
 * stage, stage_n: the caller's int16 staging buffer and its capacity in cells, grown
 * on demand; with NULL the fetch allocates and frees its own
 */
void  vrna_cuda_fetch_fML(int* dst, const size_t tri_lo, const size_t cells, const int H,
                          const int w,
                       short** stage, size_t* stage_n);
void  vrna_cuda_xfer_begin(const int n);


/* non-zero when fML is held as int16 offsets from a block baseline */
int vrna_cuda_fml_int16(void);

/* choose int16 or int32 fML from the memory budget */
void vrna_cuda_fml_int16_auto_decide(const size_t usable_bytes, const size_t full_cap_bytes32);

/*
 * fall back to int32 fML when the most negative stacking energy of the loaded
 * parameters does not satisfy the int16 offset bound for block size blk
 */
void vrna_cuda_fml_int16_vet_params(const int worst_stack, const int blk);

/*
 * block size of the int16 offset baseline, a power of two: an offset is bounded by
 * FML_BLK / 2 times the most negative stacking energy
 */
#define FML_BLK      64
#define FML_INF16    ((short)32767)   /* reserved: the cell is INF */
#define FML_BASE_UNSET INT_MIN        /* baseline not yet established */

/* the streams of a row, see device.cu */
void vrna_cuda_streams_init(void);
void vrna_cuda_streams_teardown(void);
void vrna_cuda_streams_sync(void);
void vrna_cuda_stream_hp_done(void);
void vrna_cuda_stream_wait_hp(void);
void vrna_cuda_stream_cell_done(void);
void vrna_cuda_stream_md_wait_cell(void);
void vrna_cuda_stream_md_done(void);
void vrna_cuda_stream_wait_md(void);
void vrna_cuda_stream_scan_done(int i);
void vrna_cuda_stream_wait_scan(int i);

/* the block of device memory of a chunk, see device.cu */
void          vrna_cuda_arena_count(void);
int           vrna_cuda_arena_counting(void);
int           vrna_cuda_arena_commit(void);
void          vrna_cuda_arena_alloc(void **pp, size_t bytes);
size_t        vrna_cuda_arena_bytes(size_t bytes);
void          vrna_cuda_arena_free(void);

/* the row tables of a chunk, see device.cu */
void          vrna_cuda_rowtab_reserve(const int nfiles, const int iters);
void          vrna_cuda_rowtab_begin(const int nfiles, const int iters);
void          vrna_cuda_rowtab_end(void);
size_t       *vrna_cuda_rowtab_size_host(const int i);
size_t       *vrna_cuda_rowtab_side_host(const int i);
const size_t *vrna_cuda_rowtab_size(const int i);
const size_t *vrna_cuda_rowtab_side(const int i);
void          vrna_cuda_rowtab_upload_all(void);

void vrna_cuda_c_ring_end(const int nfiles); /* final flush of the c ring */

void
vrna_cuda_int_loop_hccc_buffers(unsigned int** d_out, const size_t** off_out);

/*
 * accessors to row-shaped device buffers, which stay owned by the file that allocates
 * them. Any out parameter may be NULL. Valid between the vrna_cuda_md_setup*() and
 * the vrna_cuda_md_teardown*() of the owning file.
 */
void
vrna_cuda_int_loop_row_buffers(int** energy_min2_out, int** new_e_out);

void
vrna_cuda_md_row_buffers(int** dml_out, int** dml1_out, int** fml_prev_out,
               int** energy_min_out);

void
vrna_cuda_md_snapshot_dml(void);

/* row i of c; elementwise, no recurrence over j */
void
vrna_cuda_new_c_i(const int nfiles, const int i, const int turn, const int noGUclosure,
        const size_t* row_off_H, const size_t* size_off_H);

/* row i of the fML recurrence along j: an inclusive scan over affine min-plus maps */
void
vrna_cuda_fml_scan_i(const int nfiles, const int i, const int turn,
           const size_t* row_off_H, const size_t* size_off_H);

#ifdef __cplusplus
}
#endif

#ifdef __CUDACC__
/* record a failed CUDA call, see vrna_cuda_fail() */
#define gpuErrchk(ans) { gpuAssert((ans), __FILE__, __LINE__); }
inline void
gpuAssert(cudaError_t code, const char *file, const int line)
{
  if (code != cudaSuccess) {
    char where[256];

    snprintf(where, sizeof(where), "%s:%d", file, line);
    vrna_cuda_fail(where, cudaGetErrorString(code));
  }
}

/*
 *  The device buffers of a chunk are parts of one block, see the arena in device.cu.
 *  The functions that set a chunk up run twice: counting, where DEVICE_ALLOC() only
 *  adds up the sizes and nothing may touch the device, and again after the block
 *  has been allocated.
 */
#define DEVICE_ALLOC(pp, sz)  vrna_cuda_arena_alloc((void **)(pp), (sz))
#define DEVICE_FREE(p)        ((p) = NULL)
#define DEVICE_UPLOAD(dst, src, sz) do { \
    if (!vrna_cuda_arena_counting()) \
      gpuErrchk( cudaMemcpy((dst), (src), (sz), cudaMemcpyHostToDevice) ); \
  } while (0)
#endif

/* triangular index and record offset in 64 bit, so that nfiles * ijsize may exceed 2^31 */
#ifdef __CUDACC__
__host__ __device__
inline long long Indx(const int i, const int j) { /* j * (j - 1) / 2 + i */
  const long long j_1 = j-1; /* force a 64 bit product */
  return j*j_1/2+i;
}

/*
 * invert the flat triangular index f = j * (j - 1) / 2 + i into (i, j). The square
 * root only seeds j; the two loops make the result exact.
 */
__device__
inline void tri_unflatten(const long long f, int* pi, int* pj) {
  int j = (int)((1.0 + sqrt(1.0 + 8.0*(double)(f-1))) * 0.5);
  while((long long)j*(j-1)/2 >= f) j--;
  while((long long)(j+1)*j/2 <  f) j++;
  *pj = j;
  *pi = (int)(f - (long long)j*(j-1)/2);
}

/*
 * hard constraint of the pair with flat index f in a record of length len_H, as
 * default_pair_constraint() of constraints/hard.c computes it for a single strand
 * without noLP; 0 outside the triangle
 */
__device__
inline unsigned char hc_default(const long long f, const int len_H,
                                    const int turn, const int span,
                                    const int noGU, const int noGUclosure,
                                    const short* __restrict__ S_H,
                                    const char*  __restrict__ pair) {
  const long long cells = (long long)len_H*(len_H+1)/2;
  if(f < 1 || f > cells) return 0u;
  int i, j; tri_unflatten(f, &i, &j);

  /* the diagonal: unpaired in all loop contexts */
  if(i == j)
    return (unsigned char)VRNA_CONSTRAINT_CONTEXT_ALL_LOOPS;

  /* a pair needs i in [1, j - turn - 1] */
  if(!(j > turn + 1 && i < j - turn)) return 0u;

  /* span is that of the record; a pair is kept when (j - i) < span */
  if((j - i) >= span) return 0u;

  const int t = (int)pair[S_H[i]*8 + S_H[j]];
  if(t == 0) return 0u;
  if(t == 3 || t == 4) {
    if(noGU) return 0u;
    if(noGUclosure)
      return (unsigned char)(VRNA_CONSTRAINT_CONTEXT_ALL_LOOPS
                             & ~(VRNA_CONSTRAINT_CONTEXT_HP_LOOP
                                 | VRNA_CONSTRAINT_CONTEXT_MB_LOOP));
  }
  return (unsigned char)VRNA_CONSTRAINT_CONTEXT_ALL_LOOPS;
}

/* pair type of flat index f, as vrna_ptypes() computes it */
__device__
inline int ptype_of(const long long f, const int len_H, const int turn,
                         const short* __restrict__ S_H,
                         const char*  __restrict__ pair) {
  const long long cells = (long long)len_H*(len_H+1)/2;
  if(f < 1 || f > cells) return 0;
  int i, j; tri_unflatten(f, &i, &j);
  if(j - i < turn + 1) return 0;
  return (int)pair[S_H[i]*8 + S_H[j]];
}

/* record a flat index belongs to: binary search in the nfiles + 1 prefix sums flat_off_H */
__host__ __device__
inline int flatten_index_to_H(const size_t idx, const size_t* flat_off_H, const int nfiles) {
  int lo = 0, hi = nfiles;
  while(lo+1 < hi) {
    const int mid = lo + (hi-lo)/2;
    if(flat_off_H[mid] <= idx) lo = mid; else hi = mid;
  }
  return lo;
}

/*
 * block size for kernel from the CUDA occupancy heuristic, fallback when the query
 * fails. The heuristic assumes a grid that fills the device and is unsuitable for a
 * kernel launched with only a few blocks.
 */
template <typename KernelT>
__host__ inline int
choose_block_size(KernelT kernel, const int fallback) {
  int min_grid_size = 0, block_size = 0;
  const cudaError_t error = cudaOccupancyMaxPotentialBlockSize(
      &min_grid_size, &block_size, kernel, 0, 0);
  if (error != cudaSuccess || block_size <= 0) {
    vrna_log_warning("cudaOccupancyMaxPotentialBlockSize returned error %s (code %d), falling back"
                   " to block size %d",
                   cudaGetErrorString(error),
                   error,
                   fallback);
    return fallback;
  }
  return block_size;
}
#endif /* __CUDACC__ */

#endif
