/*
 *  CUDA kernels for hairpin and multibranch energies, c and fML
 *
 *  For one row i of all sequences of a batch: the hairpin energy, the
 *  multibranch closing energy and the multibranch stem energy of each
 *  pair (i,j), then row i of c and the scan that yields row i of fML.
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#else
/* config.h decides the layout of vrna_fold_compound_t */
#error "a .cu file must be compiled with -DHAVE_CONFIG_H (see NVCC_ALL_FLAGS)"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>

extern "C" {
#include "ViennaRNA/utils/log.h"
#include "ViennaRNA/utils/basic.h"
}
#include "ViennaRNA/utils/strings.h"
#include "ViennaRNA/utils/structures.h"
#include "ViennaRNA/datastructures/basic.h"
#include "ViennaRNA/params/basic.h"
#include "ViennaRNA/constraints/basic.h"
#include "ViennaRNA/constraints/hard.h"
#include "ViennaRNA/constraints/soft.h"

#include <cuda_runtime.h>

#undef MIN2
#define MIN2(x,y) min(x,y)

#include "cuda_internal.h"

#define BLOCK_SIZE 512


static int hp_not_set_up = 1;   /* no batch is set up */

#include "hp_mb_dev.h"


static cuda_hp_param_t* d_hp_param;

static int*           d_hp_len = NULL;   /* hairpin length term by loop size */

static char*  d_pair2;      /* pair type of two encoded bases */
static short* d_S2;          /* encoded sequences, sequence H at d_seq_off_H[H] */
static char*  d_sequence;    /* sequences as characters, same layout */

/* one bit per pair of each sequence: bit Indx2(i,j), counted from word d_hc2_off_H[H] */
static unsigned int* d_hccc_any;   /* pair allowed in any context */
static unsigned int* d_hccc_gu;    /* GU or UG pair */
static char*         d_gate_row;   /* per cell: bit 0 from d_hccc_any, bit 1 from d_hccc_gu */
static unsigned int* d_hccc_mb;    /* pair may close a multibranch loop */
static unsigned int* d_hccc_mbenc; /* pair may be a stem of a multibranch loop */

/* row buffers: column j of sequence H at d_row_off_H[H] + j */
static int* d_energy_hp_row;
static int* d_energy_mb_row;

static int* d_energy_3p00_row;

static size_t* d_row_off_H;
static size_t  g_row_total = 0;   /* length of a row buffer */
static size_t* d_hc2_off_H;
static size_t* d_seq_off_H;
static int*    d_len_H;    /* length of each sequence */
static int*    d_span_H;   /* maximum base pair span of each sequence */

extern "C" cudaStream_t vrna_cuda_stream_cell(void);
extern "C" cudaStream_t vrna_cuda_stream_hp(void);
extern "C" cudaStream_t vrna_cuda_stream_md(void);

/*
 *  The four outputs of hp_mb_3p_kernel exist twice and alternate with the
 *  parity of the row: the kernel may run for row i - 1 on its own stream
 *  while the fML scan of row i still reads the stem energies of row i.
 */
static int*  d_energy_hp_row_b   = NULL;
static int*  d_energy_mb_row_b   = NULL;
static int*  d_energy_3p00_row_b = NULL;
static char* d_gate_row_b        = NULL;

#define ROW_PARITY(i) (((i) & 1) != 0)
static inline int*  HP_ROW(int i)
{
  return (d_energy_hp_row_b   && ROW_PARITY(i)) ? d_energy_hp_row_b   : d_energy_hp_row;
}
static inline int*  MB_ROW(int i)
{
  return (d_energy_mb_row_b   && ROW_PARITY(i)) ? d_energy_mb_row_b   : d_energy_mb_row;
}
static inline int*  P3P_ROW(int i)
{
  return (d_energy_3p00_row_b && ROW_PARITY(i)) ? d_energy_3p00_row_b : d_energy_3p00_row;
}
static inline char* GATE_ROW(int i)
{
  return (d_gate_row_b        && ROW_PARITY(i)) ? d_gate_row_b        : d_gate_row;
}

static char*   d_up_ml_ok;   /* 1 where a base may be unpaired in a multibranch loop */

/* width table and row indices of the current row, owned by the row tables */
static const size_t* d_size_off_H = NULL;

#define bitsperint (8*sizeof(unsigned int))
#define Hc_ints2(length) (((length*(length+1))/2+2 + bitsperint - 1)/bitsperint)

static int g_mlbase_host = 0;
extern "C" int vrna_cuda_hp_mb_mlbase(void) { return g_mlbase_host; }

/* copy a table of P into the field of the same name and size */
#define PARAM_TABLE(F) do { static_assert(sizeof(H->F) == sizeof(P->F), #F); \
                            memcpy(H->F, P->F, sizeof(H->F)); } while (0)

void hp_param_fill(cuda_hp_param_t *H, const vrna_param_t *P){
  PARAM_TABLE(hairpin);
  PARAM_TABLE(mismatchH);
  PARAM_TABLE(mismatchM);
  PARAM_TABLE(MLintern);
  H->MLclosing  = P->MLclosing;
  H->MLbase     = P->MLbase;
  memcpy(H->rtype,       P->model_details.rtype, 8*sizeof(int));
  H->TerminalAU = P->TerminalAU;
  H->lxc        = (float)P->lxc;
  H->special_hp = P->model_details.special_hp;
  H->dangles    = P->model_details.dangles;
  PARAM_TABLE(Tetraloop_E);
  PARAM_TABLE(Tetraloops);
  PARAM_TABLE(Triloop_E);
  PARAM_TABLE(Triloops);
  PARAM_TABLE(Hexaloop_E);
  PARAM_TABLE(Hexaloops);
  H->hp_len     = NULL;   /* set by vrna_cuda_hp_mb_setup() */
}
#undef PARAM_TABLE

void load_hp_param(const vrna_param_t *P){
  cuda_hp_param_t* H = (cuda_hp_param_t*) vrna_alloc(sizeof(cuda_hp_param_t));

  hp_param_fill(H, P);
  g_mlbase_host = P->MLbase;

  DEVICE_UPLOAD(d_hp_param,H,sizeof(cuda_hp_param_t));
  free(H);
}

/*
 *  Derive the hard constraint bitmasks from the sequences. hc->mx of the fold
 *  compounds is not read: vrna_cuda_engine_supports() declines those with
 *  constraints, and the rest hold the defaults that hc_default() computes.
 *  Each thread assembles one 32 bit word of the four masks above and of the
 *  internal loop mask intenc, which has its own offsets hc_off_H.
 */
__global__ void
pack_hc_kernel(const int nfiles, const int turn,
               const int* __restrict__ span_H,
               const int noGU, const int noGUclosure,
               const short* __restrict__ S, const char* __restrict__ pair,
               const size_t* __restrict__ hc2_off_H,
               const size_t* __restrict__ hc_off_H,
               const size_t* __restrict__ seq_off_H,
               const int* __restrict__ len_H,
                     unsigned int* __restrict__ mb,
                     unsigned int* __restrict__ mbenc,
                     unsigned int* __restrict__ any,
                     unsigned int* __restrict__ gu,
                     unsigned int* __restrict__ intenc,
               const size_t word_lo, const size_t word_hi) {
  const size_t w = word_lo + (size_t)blockIdx.x*blockDim.x + threadIdx.x;
  if(w >= word_hi) return;

  const int H = flatten_index_to_H(w, hc2_off_H, nfiles);
  const size_t wH = w - hc2_off_H[H];
  const short* S_H = &S[seq_off_H[H]];
  const int n = len_H[H];

  unsigned int m_mb=0u, m_mbenc=0u, m_any=0u, m_gu=0u, m_int=0u;
  const long long base = (long long)wH * 32;
  #pragma unroll
  for(int b=0; b<32; b++) {
    const long long f = base + b;
    const unsigned char opt = hc_default(f, n, turn, span_H[H],
                                             noGU, noGUclosure, S_H, pair);
    const int pt = ptype_of(f, n, turn, S_H, pair);
    m_mb    |= ((opt & VRNA_CONSTRAINT_CONTEXT_MB_LOOP)      ? 1u : 0u) << b;
    m_mbenc |= ((opt & VRNA_CONSTRAINT_CONTEXT_MB_LOOP_ENC)  ? 1u : 0u) << b;
    m_any   |= (opt                                          ? 1u : 0u) << b;
    m_gu    |= ((pt == 3 || pt == 4)                         ? 1u : 0u) << b;
    m_int   |= ((opt & VRNA_CONSTRAINT_CONTEXT_INT_LOOP_ENC) ? 1u : 0u) << b;
  }
  mb[w] = m_mb;  mbenc[w] = m_mbenc;  any[w] = m_any;  gu[w] = m_gu;

  intenc[hc_off_H[H] + wH] = m_int;
}

#define SLOT_ALLOC(pp, sz) DEVICE_ALLOC(pp, sz)

/* allocate and fill the device buffers of this file for one batch */
PUBLIC void
vrna_cuda_hp_mb_setup(const int nfiles, vrna_fold_compound_t **VC, const int turn_,
                      const int length,
          const size_t* row_off_H) {   /* nfiles + 1 entries */
  if(!hp_not_set_up) return;
  SLOT_ALLOC(&d_row_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_row_off_H, row_off_H, (size_t)(nfiles+1)*sizeof(size_t));

  {
    SLOT_ALLOC(&d_hp_param, sizeof(cuda_hp_param_t));
    const size_t pair_size = (NBPAIRS+1)*(NBPAIRS+1)*sizeof(char);
    SLOT_ALLOC(&d_pair2, pair_size);
  }
  {
    load_hp_param(VC[0]->params);

    char pair_[NBPAIRS+1][NBPAIRS+1];
    const vrna_md_t *md = &(VC[0]->params->model_details);
    for(int x=0;x<=NBPAIRS;x++)
      for(int y=0;y<=NBPAIRS;y++)
        pair_[x][y] = md->pair[x][y];
    const size_t pair_size = (NBPAIRS+1)*(NBPAIRS+1)*sizeof(char);
    DEVICE_UPLOAD(d_pair2,pair_,pair_size);
  }

  std::vector<size_t> hc2_off_v(nfiles + 1);
  size_t *hc2_off_H = hc2_off_v.data();
  hc2_off_H[0] = 0;
  for(int H=0;H<nfiles;H++) hc2_off_H[H+1] = hc2_off_H[H] + Hc_ints2((size_t)VC[H]->length);
  SLOT_ALLOC(&d_hc2_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_hc2_off_H, hc2_off_H, (size_t)(nfiles+1)*sizeof(size_t));

  size_t size = hc2_off_H[nfiles]*sizeof(unsigned int);
  SLOT_ALLOC(&d_hccc_any, size);
  SLOT_ALLOC(&d_hccc_gu, size);
  SLOT_ALLOC(&d_hccc_mb, size);
  SLOT_ALLOC(&d_hccc_mbenc, size);

  std::vector<size_t> seq_off_v(nfiles + 1);
  size_t *seq_off_H = seq_off_v.data();
  seq_off_H[0] = 0;
  for(int H=0;H<nfiles;H++) seq_off_H[H+1] = seq_off_H[H] + ((size_t)VC[H]->length+2);
  SLOT_ALLOC(&d_seq_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  DEVICE_UPLOAD(d_seq_off_H, seq_off_H, (size_t)(nfiles+1)*sizeof(size_t));
  {
    std::vector<int> len_v(nfiles);
    int *len_H = len_v.data();
    for(int H=0;H<nfiles;H++) len_H[H] = (int)VC[H]->length;
    SLOT_ALLOC(&d_len_H, (size_t)nfiles*sizeof(int));
    DEVICE_UPLOAD(d_len_H, len_H, (size_t)nfiles*sizeof(int));
  }
  {
    /* without --maxBPspan the span is the length of each sequence */
    std::vector<int> span_v(nfiles);
    int *span_H = span_v.data();
    for(int H=0;H<nfiles;H++) {
      const int mbs = VC[H]->params->model_details.max_bp_span;
      span_H[H] = (mbs > 0) ? mbs : (int)VC[H]->length;
    }
    SLOT_ALLOC(&d_span_H, (size_t)nfiles*sizeof(int));
    DEVICE_UPLOAD(d_span_H, span_H, (size_t)nfiles*sizeof(int));
  }

  {
    /* length term in double precision, as in vrna_E_hairpin() */
    const vrna_param_t *Pp = VC[0]->params;
    const size_t n = (size_t)length + 2;
    SLOT_ALLOC(&d_hp_len, n*sizeof(int));
    int* hb = (int*) vrna_alloc(n*sizeof(int));
    for(size_t s = 0; s < n; s++)
      hb[s] = (s <= 30) ? Pp->hairpin[s]
                        : Pp->hairpin[30] + (int)(Pp->lxc * log((double)s / 30.));
    DEVICE_UPLOAD(d_hp_len, hb, n*sizeof(int));
    free(hb);
    const int* dp = d_hp_len;
    DEVICE_UPLOAD((char*)d_hp_param + offsetof(cuda_hp_param_t, hp_len), &dp, sizeof(dp));
  }

  size = seq_off_H[nfiles]*sizeof(short);
  SLOT_ALLOC(&d_S2, size);
  short* Sbuff = (short*) vrna_alloc(size);
  for(int H=0;H<nfiles;H++)
    memcpy(&Sbuff[seq_off_H[H]], VC[H]->sequence_encoding,
           ((size_t)VC[H]->length+2)*sizeof(short));
  DEVICE_UPLOAD(d_S2,Sbuff,size);
  free(Sbuff);

  size = seq_off_H[nfiles]*sizeof(char);
  SLOT_ALLOC(&d_sequence, size);
  char* seqbuff = (char*) vrna_alloc(seq_off_H[nfiles]);
  for(int H=0;H<nfiles;H++) {
    const size_t len = strlen(VC[H]->sequence);
    memcpy(&seqbuff[seq_off_H[H]],VC[H]->sequence,len);
  }
  DEVICE_UPLOAD(d_sequence,seqbuff,size);
  free(seqbuff);

  size = seq_off_H[nfiles]*sizeof(char);
  /* the unused tail of a slot stays 0, which reads as not allowed */
  SLOT_ALLOC(&d_up_ml_ok, size);
  /* hc->up_ml exists in a prepared fold compound only */
  if(!vrna_cuda_arena_counting()) {
    char* upbuff = (char*) vrna_alloc(seq_off_H[nfiles]);
    for(int H=0;H<nfiles;H++) {
      const int len_H = (int)VC[H]->length;
      for(int j=0;j<=len_H+1;j++)
        upbuff[seq_off_H[H]+j] = (VC[H]->hc->up_ml[j] > 0) ? 1 : 0;
    }
    DEVICE_UPLOAD(d_up_ml_ok,upbuff,size);
    free(upbuff);
  }

  g_row_total = row_off_H[nfiles];
  size = g_row_total*sizeof(int);
  SLOT_ALLOC(&d_energy_hp_row, size);
  SLOT_ALLOC(&d_energy_mb_row, size);
  SLOT_ALLOC(&d_energy_3p00_row, size);
  SLOT_ALLOC(&d_gate_row, g_row_total*sizeof(char));
  SLOT_ALLOC(&d_energy_hp_row_b, size);
  SLOT_ALLOC(&d_energy_mb_row_b, size);
  SLOT_ALLOC(&d_energy_3p00_row_b, size);
  SLOT_ALLOC(&d_gate_row_b, g_row_total*sizeof(char));
  if(vrna_cuda_arena_counting()) return;

  /* everything pack_hc_kernel reads exists at this point */
  {
    unsigned int* d_intenc = NULL;
    const size_t* d_hcoff  = NULL;
    /* allocated by vrna_cuda_int_loop_setup() */
    vrna_cuda_int_loop_hccc_buffers(&d_intenc, &d_hcoff);
    const vrna_md_t* md_ = &(VC[0]->params->model_details);
    const size_t w_lo = 0;
    const size_t w_hi = hc2_off_H[nfiles];
    const int    bs  = 256;
    const size_t nbl = (w_hi - w_lo + bs - 1)/bs;
    if(nbl > 2147483647u) {
      vrna_log_error("hard constraint masks: %zu blocks exceed the grid of a kernel", nbl);
      exit(EXIT_FAILURE);
    }
    pack_hc_kernel<<<(int)nbl,bs>>>(nfiles, turn_, d_span_H,
                                    md_->noGU, md_->noGUclosure,
                                    d_S2, d_pair2,
                                    d_hc2_off_H, d_hcoff, d_seq_off_H, d_len_H,
                                    d_hccc_mb, d_hccc_mbenc, d_hccc_any,
                                    d_hccc_gu, d_intenc, w_lo, w_hi);
    gpuErrchk( cudaPeekAtLastError() );
    gpuErrchk( cudaDeviceSynchronize() );

  }

  hp_not_set_up = 0;
}

/* release the buffers of the chunk and its block of device memory */
PUBLIC void
vrna_cuda_hp_mb_teardown(void) {
  /* all work on the row streams must end before its buffers are freed */
  vrna_cuda_streams_sync();
  vrna_cuda_streams_teardown();
  vrna_cuda_arena_free();
  if(hp_not_set_up) return;
  DEVICE_FREE(d_hccc_any);
  DEVICE_FREE(d_hccc_gu);
  DEVICE_FREE(d_gate_row);
  if(d_gate_row_b) { DEVICE_FREE(d_gate_row_b); d_gate_row_b = NULL; }
  DEVICE_FREE(d_hccc_mb);
  DEVICE_FREE(d_hccc_mbenc);
  DEVICE_FREE(d_S2);
  DEVICE_FREE(d_sequence);
  DEVICE_FREE(d_up_ml_ok);
  if(d_hp_len) { DEVICE_FREE(d_hp_len); d_hp_len = NULL; }
  DEVICE_FREE(d_energy_hp_row);
  DEVICE_FREE(d_energy_mb_row);
  DEVICE_FREE(d_energy_3p00_row);
  if(d_energy_hp_row_b)   { DEVICE_FREE(d_energy_hp_row_b);   d_energy_hp_row_b = NULL; }
  if(d_energy_mb_row_b)   { DEVICE_FREE(d_energy_mb_row_b);   d_energy_mb_row_b = NULL; }
  if(d_energy_3p00_row_b) { DEVICE_FREE(d_energy_3p00_row_b); d_energy_3p00_row_b = NULL; }
  DEVICE_FREE(d_row_off_H);
  DEVICE_FREE(d_hc2_off_H);
  DEVICE_FREE(d_seq_off_H);
  DEVICE_FREE(d_len_H);
  DEVICE_FREE(d_span_H);
  DEVICE_FREE(d_hp_param);
  DEVICE_FREE(d_pair2);
  d_size_off_H = NULL;   /* borrowed, not freed here */
  hp_not_set_up = 1;
}

/*
 *  Device memory of this file for one more sequence of the given length, part of
 *  the size formula vrna_cuda_bytes_per_record()
 */
PUBLIC size_t
vrna_cuda_hp_mb_loop_bytes_per_file(const int length) {
  /* the entries of the record in the three offset tables, d_len_H and d_span_H */
  const size_t off_bytes        = 3*sizeof(size_t) + 2*sizeof(int);
  const size_t hccc_mb_bytes    = Hc_ints2(length)*sizeof(unsigned int);
  const size_t hccc_mbenc_bytes = Hc_ints2(length)*sizeof(unsigned int);
  const size_t hccc_any_bytes   = Hc_ints2(length)*sizeof(unsigned int);
  const size_t hccc_gu_bytes    = Hc_ints2(length)*sizeof(unsigned int);
  const size_t gate_row_bytes   = (size_t)(length+1)*sizeof(char);
  const size_t s2_bytes         = (size_t)(length+2)*sizeof(short);
  const size_t sequence_bytes   = (size_t)(length+2)*sizeof(char);
  const size_t hp_row_bytes     = (size_t)(length+1)*sizeof(int);
  const size_t mb_row_bytes     = (size_t)(length+1)*sizeof(int);
  const size_t p3p00_row_bytes  = (size_t)(length+1)*sizeof(int);
  const size_t up_ml_bytes      = (size_t)(length+2)*sizeof(char);
  /* second copy of the four outputs of hp_mb_3p_kernel */
  const size_t ov2_bytes        = (size_t)(length+1)*(3*sizeof(int) + sizeof(char));
  return off_bytes + ov2_bytes
       + hccc_mb_bytes + hccc_mbenc_bytes + hccc_any_bytes + hccc_gu_bytes
       + s2_bytes + sequence_bytes + up_ml_bytes
       + hp_row_bytes + mb_row_bytes + p3p00_row_bytes + gate_row_bytes;
}

/*
 *  Device memory of this file for n sequences whose longest has length lmax: the hairpin
 *  length term, and the two row tables, with a row per row of the longest sequence and a
 *  slot per sequence and for their end column
 */
PUBLIC size_t
vrna_cuda_hp_mb_loop_bytes_at_lmax(const int n, const int lmax) {
  const size_t hp_len_bytes = (size_t)(lmax+2)*sizeof(int);
  const size_t rowtab_bytes = (size_t)(lmax+1)*2*((size_t)n+1)*sizeof(size_t);
  return hp_len_bytes + rowtab_bytes;
}

/*
 *  Device memory of this file for a chunk, whatever its records: the hairpin parameters,
 *  the pair table, the end entries of the three offset tables, and the rounding of the
 *  other 21 requests of vrna_cuda_hp_mb_setup() and the 2 of vrna_cuda_rowtab_reserve()
 *  to the arena alignment
 */
PUBLIC size_t
vrna_cuda_hp_mb_loop_bytes_per_chunk(void) {
  return vrna_cuda_arena_bytes(sizeof(cuda_hp_param_t))
       + vrna_cuda_arena_bytes((NBPAIRS+1)*(NBPAIRS+1)*sizeof(char))
       + 3*sizeof(size_t)
       + 23*vrna_cuda_arena_bytes(1);
}

#include "hp_mb_cells.inc"

__global__ void
hp_mb_3p_kernel(const int nfiles, const int i_row, const int turn, const int length,
                 const short* __restrict__ S,
                 const char*  __restrict__ seq,
                 const char*  __restrict__ pair,
                 const unsigned int* __restrict__ hccc_mb,
                 const unsigned int* __restrict__ hccc_mbenc,
                 const unsigned int* __restrict__ hccc_any,
                 const unsigned int* __restrict__ hccc_gu,
                 const cuda_hp_param_t* __restrict__ P,
                       int* __restrict__ energy_hp_row,
                       int* __restrict__ energy_mb_row,
                       int* __restrict__ energy_3p00_row,
                      char* __restrict__ gate_row,
                 const size_t* __restrict__ row_off_H,
                 const size_t* __restrict__ hc2_off_H,
                 const size_t* __restrict__ seq_off_H,
                 const int* __restrict__ len_H,
                 const size_t* __restrict__ size_off_H, const size_t total) {
  hp_mb_3p_cell(nfiles, i_row, turn, length, S, seq, pair,
                hccc_mb, hccc_mbenc, hccc_any, hccc_gu, P,
                energy_hp_row, energy_mb_row, energy_3p00_row, gate_row,
                row_off_H, hc2_off_H, seq_off_H, len_H, size_off_H, total,
                (size_t)blockIdx.x*blockDim.x+threadIdx.x);
}

/*
 *  Block size and tile width of the fML scan. The composition is exactly
 *  associative over int, so the result does not depend on the width.
 */
#define FML_SCAN_THREADS 256

#include "fml_scan_block.inc"

/* one block per sequence, since the scan carries state along j */
template<int TW>
__global__ void
fml_scan_kernel(const int nfiles, const int i_row, const int turn,
                const int*  __restrict__ new_e,
                const int*  __restrict__ e3p00,
                const int*  __restrict__ fml_prev,
                const char* __restrict__ up_ml_ok,
                const cuda_hp_param_t* __restrict__ P,
                      int*  __restrict__ energy_min,
                const size_t* __restrict__ row_off_H,
                const size_t* __restrict__ seq_off_H,
                const size_t* __restrict__ size_off_H) {
  const int H = blockIdx.x;
  if(H >= nfiles) return;
  __shared__ int sa[TW];
  __shared__ int sc[TW];
  fml_scan_block<TW>(nfiles, i_row, turn, new_e, e3p00, fml_prev, up_ml_ok, P, energy_min,
                     row_off_H, seq_off_H, size_off_H,
                     H, sa, sc);
}

/* point this file at the tables of row i */
static void
bind_row_tables(const int i) {
  d_size_off_H = vrna_cuda_rowtab_size(i);
}

/* launch the fML scan of row i */
PUBLIC void
vrna_cuda_fml_scan_i(const int nfiles, const int i, const int turn,
           const size_t* row_off_H,
           const size_t* size_off_H) {
  if(size_off_H[nfiles]==0) return;

  int* d_new_e_ = NULL;
  vrna_cuda_int_loop_row_buffers(NULL, &d_new_e_);
  int* d_fml_prev_ = NULL; int* d_energy_min_ = NULL;
  vrna_cuda_md_row_buffers(NULL, NULL, &d_fml_prev_, &d_energy_min_);

  bind_row_tables(i);

  /* row i of c must be complete before the scan reads it */
  vrna_cuda_stream_md_wait_cell();
  fml_scan_kernel<FML_SCAN_THREADS><<<nfiles,FML_SCAN_THREADS,0,vrna_cuda_stream_md()>>>(nfiles, i,
                                                                                         turn,
                                     d_new_e_, P3P_ROW(i),
                                     d_fml_prev_,
                                     d_up_ml_ok, d_hp_param, d_energy_min_,
                                     d_row_off_H, d_seq_off_H, d_size_off_H);
  gpuErrchk( cudaPeekAtLastError() );
  /* the row outputs of this parity may be overwritten from here on */
  vrna_cuda_stream_scan_done(i);
}

__global__ void
new_c_kernel(const int nfiles, const int i_row, const int turn, const int noGUclosure,
             const int*  __restrict__ energy_min2,
             const int*  __restrict__ energy_hp_row,
             const int*  __restrict__ energy_mb_row,
             const char* __restrict__ gate_row,
             const int*  __restrict__ dml1,
             const size_t* __restrict__ seq_off_H,
                   int*  __restrict__ new_e,
             const size_t* __restrict__ row_off_H,
             const size_t* __restrict__ size_off_H, const size_t total) {
  new_c_cell(nfiles, i_row, turn, noGUclosure, energy_min2, energy_hp_row, energy_mb_row, gate_row,
             dml1, seq_off_H, new_e, row_off_H, size_off_H, total,
             (size_t)blockIdx.x*blockDim.x+threadIdx.x);
}

/* launch new_c_kernel for row i */
PUBLIC void
vrna_cuda_new_c_i(const int nfiles, const int i, const int turn, const int noGUclosure,
        const size_t* row_off_H,
        const size_t* size_off_H) {
  const size_t total = size_off_H[nfiles];
  if(total==0) return;

  int* d_energy_min2_ = NULL; int* d_new_e_ = NULL;
  vrna_cuda_int_loop_row_buffers(&d_energy_min2_, &d_new_e_);
  int* d_dml1_ = NULL;
  vrna_cuda_md_row_buffers(NULL, &d_dml1_, NULL, NULL);

  static int block_size = 0;
  if(!block_size)
    block_size = choose_block_size(new_c_kernel, BLOCK_SIZE);

  bind_row_tables(i);

  const size_t nblocks = (total + block_size - 1)/block_size;
  /* new_c_kernel reads the outputs of hp_mb_3p_kernel and DMLi of row i + 1 */
  vrna_cuda_stream_wait_hp();
  vrna_cuda_stream_wait_md();
  new_c_kernel<<<(int)nblocks,block_size,0,vrna_cuda_stream_cell()>>>(nfiles, i, turn, noGUclosure,
                                            d_energy_min2_, HP_ROW(i), MB_ROW(i),
                                            GATE_ROW(i), d_dml1_,
                                            d_seq_off_H, d_new_e_,
                                            d_row_off_H, d_size_off_H, total);
  gpuErrchk( cudaPeekAtLastError() );
}

/* launch hp_mb_3p_kernel for row i; the results stay on the device */
PUBLIC void
vrna_cuda_hp_mb_3p_i(const int nfiles, vrna_fold_compound_t **VC,
           const int i, const int turn, const int length,
           const size_t* size_off_H) {
  const size_t total = size_off_H[nfiles];
  if(total==0) return;

  static int block_size = 0;
  if(!block_size)
    block_size = choose_block_size(hp_mb_3p_kernel, BLOCK_SIZE);

  bind_row_tables(i);

  const int nblocks = (total + block_size - 1)/block_size;
  /* the scan two rows back must have finished reading this parity */
  vrna_cuda_stream_wait_scan(i);
  hp_mb_3p_kernel<<<nblocks,block_size,0,vrna_cuda_stream_hp()>>>(nfiles, i, turn, length,
                                          d_S2, d_sequence, d_pair2,
                                          d_hccc_mb, d_hccc_mbenc,
                                          d_hccc_any, d_hccc_gu, d_hp_param,
                                          HP_ROW(i), MB_ROW(i), P3P_ROW(i),
                                          GATE_ROW(i),
                                          d_row_off_H, d_hc2_off_H, d_seq_off_H, d_len_H,
                                          d_size_off_H, total);
  gpuErrchk( cudaPeekAtLastError() );
  vrna_cuda_stream_hp_done();

}

/* buffers of this file read by the sparse multibranch decomposition */
extern "C" void
vrna_cuda_hp_mb_md_sparse_buffers(const char **up_ml_ok, const size_t **seq_off_H)
{
  *up_ml_ok  = d_up_ml_ok;
  *seq_off_H = d_seq_off_H;
}
