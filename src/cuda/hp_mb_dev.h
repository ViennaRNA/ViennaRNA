/*
 *  device helpers shared by the hairpin and multibranch kernels
 */
#ifndef VRNA_CUDA_HP_MB_DEV_H
#define VRNA_CUDA_HP_MB_DEV_H

/* width of one word of a hard constraint bitmask */
#ifndef bitsperint
#define bitsperint (8*sizeof(unsigned int))
#endif

typedef struct  cuda_hp_param_s cuda_hp_param_t;
struct cuda_hp_param_s {
  int   hairpin[31];
  int   mismatchH[NBPAIRS+1][5][5];
  int   mismatchM[NBPAIRS+1][5][5];
  int   MLintern[NBPAIRS+1];
  int   MLclosing;
  int   MLbase;
  int   rtype[8];
  int   TerminalAU;
  float lxc;
  int   special_hp;
  int   dangles;    /* 0 or 2 */
  int   Tetraloop_E[200];
  char  Tetraloops[1401];
  int   Triloop_E[40];
  char  Triloops[241];
  int   Hexaloop_E[40];
  char  Hexaloops[1801];
  /* length term of a hairpin by size, computed on the host as vrna_E_hairpin() does */
  const int* hp_len;
};

/* fill every field of H from P, except hp_len */
void hp_param_fill(cuda_hp_param_t *H, const vrna_param_t *P);

__device__ inline unsigned char
Ptype2(const short* __restrict__ S, const char* __restrict__ pair, const int i, const int j) {
  return pair[S[i]*8 + S[j]];
}

__device__ inline int
Indx2(const int i, const int j) {
  return j*(j-1)/2+i;
}

/* test bit ij of a hard constraint bitmask */
__device__ inline int
Hc2(const int ij, const unsigned int* __restrict__ hccc){
  const int I = ij/bitsperint;
  const unsigned int m = hccc[I];
  return (m >> (ij - I*bitsperint)) & 1;
}

/*
 *  Reproduces vrna_E_hairpin(). seq points at the base before the closing
 *  pair's 5' base.
 */
__device__ inline int
E_Hairpin_device(const int size, const int type, const int si1, const int sj1,
                  const char* __restrict__ seq, const cuda_hp_param_t* __restrict__ P) {
  int energy;

  energy = P->hp_len[size];

  if(size < 3) return energy; /* should only be the case when folding alignments */

  if(P->special_hp){
    if(size == 4){
      char tl[7] = {0};
      for(int k=0;k<6;k++) tl[k] = seq[k];
      for(int off=0; off+7<=1401; off+=7){
        if(P->Tetraloops[off]==0) break;
        int match=1;
        for(int k=0;k<6;k++) if(P->Tetraloops[off+k]!=tl[k]) { match=0; break; }
        if(match) return P->Tetraloop_E[off/7];
      }
    }
    else if(size == 6){
      char tl[9] = {0};
      for(int k=0;k<8;k++) tl[k] = seq[k];
      for(int off=0; off+9<=1801; off+=9){
        if(P->Hexaloops[off]==0) break;
        int match=1;
        for(int k=0;k<8;k++) if(P->Hexaloops[off+k]!=tl[k]) { match=0; break; }
        if(match) return P->Hexaloop_E[off/9];
      }
    }
    else if(size == 3){
      char tl[6] = {0,0,0,0,0,0};
      for(int k=0;k<5;k++) tl[k] = seq[k];
      for(int off=0; off+6<=241; off+=6){
        if(P->Triloops[off]==0) break;
        int match=1;
        for(int k=0;k<5;k++) if(P->Triloops[off+k]!=tl[k]) { match=0; break; }
        if(match) return P->Triloop_E[off/6];
      }
      return energy + (type>2 ? P->TerminalAU : 0);
    }
  }
  energy += P->mismatchH[type][si1][sj1];
  return energy;
}

/*
 *  Reproduces vrna_E_multibranch_stem() for dangle models 0 and 2: si1
 *  and sj1 are both -1 for a bare stem (model 0) or both bases (model 2).
 *  The one-sided cases are absent; odd dangle models are refused before
 *  the fold starts.
 */
__device__ inline int
E_MLstem_device(const int type, const int si1, const int sj1,
                const cuda_hp_param_t* __restrict__ P) {
  int energy = ((si1 >= 0) && (sj1 >= 0)) ? P->mismatchM[type][si1][sj1] : 0;
  if(type > 2) energy += P->TerminalAU;
  energy += P->MLintern[type];
  return energy;
}

/* addition that keeps INF: the result is INF when either operand is */
__device__ __forceinline__ int fml_tadd(const int x, const int y) {
  return (x == INF || y == INF) ? INF : x + y;
}

__device__ __forceinline__ int fml_tmin(const int x, const int y) { return (x < y) ? x : y; }

#endif /* VRNA_CUDA_HP_MB_DEV_H */
