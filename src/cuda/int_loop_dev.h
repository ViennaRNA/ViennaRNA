/*
 *  Device helpers of the interior-loop kernels, included by every translation unit that
 *  evaluates the recursion, so that they are inlined there
 */
#ifndef VRNA_CUDA_INT_LOOP_DEV_H
#define VRNA_CUDA_INT_LOOP_DEV_H

/* bits per word of the hard-constraint mask */
#ifndef bitsperint
#define bitsperint (8*sizeof(unsigned int))
#endif

/* the fields of vrna_param_t and vrna_md_t that are read on the device */
typedef struct  cuda_param_s       cuda_param_t;
struct cuda_param_s {
  int     stack[NBPAIRS+1][NBPAIRS+1];
  int     bulge[MAXLOOP+1];
  int     ninio2;
  int     internal_loop[MAXLOOP+1];
  int     TerminalAU;
  float   lxc;
  int     pad1[31];
  int     mismatchI[NBPAIRS+1][5][5];
  int     pad2[24];
  int     mismatch1nI[NBPAIRS+1][5][5];
  int     pad3[24];
  int     mismatch23I[NBPAIRS+1][5][5];
  int     pad4[24];
  int     int11[NBPAIRS+1][NBPAIRS+1][5][5];
  int     int21[NBPAIRS+1][NBPAIRS+1][5][5][5];
  int     int22[NBPAIRS+1][NBPAIRS+1][5][5][5][5];
  int     max_ninio;  /* MAX_NINIO, which a parameter file may change */
  int     rtype[8];
  int     noGUclosure;
  int     dangles;
};

/* fill every field from P */
void il_param_fill(cuda_param_t *H, const vrna_param_t *P);

/* words per record of the packed sequences: ten bases of 3 bits per word */
#define S_STRIDE(length) (((length) + 2 + 9) / 10)

/* base i (0..4) of record H, which owns s_stride consecutive words of S */
__device__ inline
int unpack(const unsigned int* S, const int H, const int s_stride, const int i){
  const int I = i/10;
  const int shift = (i - I*10)*3;
  const int out = (S[(size_t)H*s_stride + I] >> shift) & 7;
  return out;
}

/* pair type of (i,j), 0 if the bases do not pair; pair is [8][8] */
__device__ inline unsigned char
Ptype(const unsigned int* __restrict__ S, const char* __restrict__ pair,
      const int H, const int s_stride, const int i, const int j) {

  const int si = unpack(S,H,s_stride,i);
  const int sj = unpack(S,H,s_stride,j);

  return pair[si*8 + sj];

}

/* smallest q of a pair (p,q) inside (i,j) */
__device__ inline int 
Min_q(const int i, const int j, const int turn_) {
  return MAX2(i+turn+2, j - MAXLOOP - 1);
}

/* bit ij of the hard-constraint mask, VRNA_CONSTRAINT_CONTEXT_INT_LOOP_ENC */
__device__ inline
int Hc(const int ij, const unsigned int* __restrict__ hccc){
  const int I = ij/bitsperint;
  const unsigned int m = hccc[I];
  const int ans = (m >> (ij - I*bitsperint)) & 1;
  return ans;
}

/*
 *  Mask of the inner pairs (p0 + row, q0 + column) that the hard constraints allow, bit
 *  `row` for row = 0..column. The bits are consecutive in hccc, since Indx(p,q) =
 *  q(q-1)/2 + p, and may straddle two words.
 */
__device__ inline
unsigned int decode_column(const int p0, const int q0, const int column,
                            const unsigned int* __restrict__ hccc) {
  const int mask_size = column + 1;
  const int pq = Indx(p0, q0+column);
  const int I  = pq/bitsperint;
  const int x  = pq - I*bitsperint;
  unsigned int mask = hccc[I];
  mask = mask >> x;  /* remove bits below pq */
  if(mask_size+x > 32) {  /* the column continues in the next word */
    unsigned int m2 = hccc[I+1];
    m2 = m2 & (~((~0) << (mask_size+x-32)));
    m2 = m2 << (32-x);
    mask = mask | m2;
  } else {
    mask = mask & (~((~0)<< mask_size));
  }
  return mask;
}

/* what Energy() needs of the closing pair (i,j) */
struct cell_inv_t { int type; int si1; int sj1; };

__device__ inline cell_inv_t
cell_invariants(const unsigned int* __restrict__ S, const char* __restrict__ pair_,
                const int H, const int s_stride, const int i, const int j) {
  cell_inv_t c;
  /* type 0 becomes 7, as in vrna_get_ptype_md() */
  const unsigned char t = Ptype(S,pair_,H,s_stride,i,j);
  c.type = (t == 0) ? 7 : (int)t;
  c.si1  = unpack(S,H,s_stride,i+1);
  c.sj1  = unpack(S,H,s_stride,j-1);
  return c;
}

/*
 *  Reads the last 32 rows of c, row p in slot p & 31, each slot laid out as a row buffer
 *  (row_off_H[H] + q). Row i needs c(p,q) for p in [i + 1, i + MAXLOOP + 1] only, and
 *  those rows have distinct slots.
 */
struct c_ring_reader {
  const int *base;                /* the ring, offset by this record's row_off_H */
  size_t     stride;              /* ints per slot: the chunk's row_total        */

  __device__ __forceinline__ int
  operator()(const int p, const int q) const {
    return base[(size_t)(p & 31) * stride + q];
  }
};

/* c(p,q) plus the energy of the loop between (i,j) and (p,q), or INF if it is not allowed */
__device__ inline int
Energy(const int H, const int s_stride, const int i, const int j, const int q, const int p,
       const cell_inv_t ci,
          c_ring_reader c_tri,
          const unsigned int* __restrict__ S, const char* __restrict__ pair_,
          const cuda_param_t __restrict__ *P,
          const int TerminalAU,
          const int ninio2,
          const int bulge[MAXLOOP+1],
          const int internal_loop[MAXLOOP+1],
          const float lxc,
          const int mismatchI[NBPAIRS+1][5][5],
          const int mismatch1nI[NBPAIRS+1][5][5],
          const int mismatch23I[NBPAIRS+1][5][5],
          const int stack[NBPAIRS+1][NBPAIRS+1],
          const int int11[NBPAIRS+1][NBPAIRS+1][5][5],
          const int int21[NBPAIRS+1][NBPAIRS+1][5][5][5],
          const int int22[NBPAIRS+1][NBPAIRS+1][5][5][5][5]){


  int energy = INF;

          const int pp = p -(i+1);


          const int pq = Indx(p,q);
          {
            energy = c_tri(p,q);
            if(energy != INF){
              const int type = ci.type;
              /* type 0 becomes 7 before rtype[] is applied, as in the library */
              const unsigned char t2_raw   = Ptype(S,pair_,H,s_stride,p,q);
              const unsigned char type_2   = (unsigned char)P->rtype[(t2_raw == 0) ? 7 : t2_raw];

              const int u1 = p - 1 - i;
              const int u2 = j - 1 - q;

              /*
               *  with noGUclosure a GU pair neither closes nor is enclosed by a bulge or
               *  interior loop; stacks (u1 == u2 == 0) are exempt. Tested here, since INF
               *  returned by IntLoop_X() would be added to c(p,q) and fall below INF.
               */
              if (P->noGUclosure && (u1 || u2) &&
                  ((type == 3) || (type == 4) || (type_2 == 3) || (type_2 == 4)))
                return INF;

              const int ns = (u1>u2)? u2 : u1;
              const int nl = (u1>u2)? u1 : u2;

              const int si1 = ci.si1;
              const int sj1 = ci.sj1;
              const int sp1 = unpack(S,H,s_stride,i+pp);
              const int sq1 = unpack(S,H,s_stride,q+1);

              energy += IntLoop_X(u1, ns, nl, type, type_2,
                                  si1, sj1, sp1, sq1,
                                  TerminalAU,ninio2,P->max_ninio,
                                  P->bulge,P->internal_loop,lxc,
                                  mismatchI,
                                  mismatch1nI,
                                  mismatch23I,
                                  P->stack,
                                  P->int11,
                                  P->int21,
                                  P->int22);
            }
          }
          return energy;
}

#endif /* VRNA_CUDA_INT_LOOP_DEV_H */
