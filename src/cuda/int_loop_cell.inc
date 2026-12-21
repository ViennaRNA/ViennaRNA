/*
 *  One cell of the interior-loop sweep. One warp evaluates one cell: all 32 lanes call
 *  int_loop_warp_cell_r() together, since every shuffle in it names all 32 lanes.
 */

#ifndef LY_U0
#define LY_U0   6
#define LY_NU   (MAXLOOP - LY_U0 + 1)            /* 25 planes: u = 6..30 */
#endif

/*
 *  Rows u1 of the column with the given u2 that the cell enumerates itself. The generic
 *  interior loops (short side >= 2, not 2x2, 2x3, 3x2) come from the table of
 *  int_loop_lyngso.inc.
 */
__device__ __forceinline__ unsigned int
ly_direct_mask(const int u2)
{
  return (u2 <= 1) ? 0xffffffffu        /* stacks, bulges, 1xn: every u1           */
       : (u2 == 2) ? 0xfu               /* u1 0..3: bulge, 1x2, 2x2, 3x2 (special) */
       : (u2 == 3) ? 0x7u               /* u1 0..2: bulge, 1x3, 2x3 (special)      */
       :             0x3u;              /* u1 0..1: bulge, 1xn                     */
}

__device__ inline void
int_loop_warp_cell_r(const int nfiles, const int i_row, const int length,
                const int TerminalAU, const int ninio2,
                const cuda_param_t* __restrict__ P, const float lxc,
                const char* __restrict__ pair_,
                const unsigned int* __restrict__ S,
                const unsigned int* __restrict__ hccc,
                c_ring_reader cread,
                const size_t* __restrict__ row_off_H,
                const size_t* __restrict__ hc_off_H,
                const size_t* __restrict__ size_off_H,
                      int* __restrict__ energy_min,
                   const int H, const size_t local, const int lane,
                   /* planes of G for this row, [u - LY_U0][row_total], and row_total */
                   const int* __restrict__ ly_G = NULL, const size_t ly_rt = 0) {
  const int i = i_row;
  const int j = (int)local + i + turn + 1;

  const long long ij = Indx(i,j);
  int energy = INF;

  if(Hc(ij,&hccc[hc_off_H[H]])) {
    const int p0 = i+1;
    const int q0 = Min_q(i,j,turn);
    const int maxcol = MIN2(MAXLOOP,(j - 1) - q0);
    const unsigned int* __restrict__ hccc_H = &hccc[hc_off_H[H]];

    const cell_inv_t ci = cell_invariants(S,pair_,H,S_STRIDE(length),i,j);

    /* lane c owns column c; maxcol <= MAXLOOP, so one warp covers every column */
    unsigned int lane_mask = 0u;
    int          popc    = 0;
    if(lane <= maxcol) {
      lane_mask = decode_column(p0,q0,lane,hccc_H);
      lane_mask &= ly_direct_mask((j - 1 - q0) - lane);   /* this column's u2 */
      popc    = __popc(lane_mask);
    }

    /* inclusive prefix sum of popc over the lanes */
    int incl = popc;
#pragma unroll
    for(int off = 1; off < 32; off <<= 1) {
      const int nv = __shfl_up_sync(0xffffffff, incl, off);
      if(lane >= off) incl += nv;
    }
    const int excl  = incl - popc;
    const int total = __shfl_sync(0xffffffff, incl, 31);

    const int iters = (total + 31) >> 5;                        /* the same in every lane */

    /* iters and k are the same in every lane, so all 32 lanes reach each shuffle below */
    int acc = INF;

    for(int k = 0; k < iters; k++) {
      const int  w    = (k << 5) + lane;
      const bool has  = (w < total);

      /* smallest column c with prefix[c + 1] > w, in a fixed number of steps for all lanes */
      int lo = 0;
      int hi = (maxcol > 0) ? maxcol : 0;
#pragma unroll
      for(int st = 0; st < 5; st++) {
        const int  mid = (lo + hi) >> 1;
        const int  v   = __shfl_sync(0xffffffff, incl, mid);
        const bool act = (lo < hi);
        const bool go  = act && (v > w);
        hi = go ? mid : hi;
        lo = (act && !go) ? (mid + 1) : lo;
      }
      const int column = lo;

      /* mask and prefix of that column, from the lane that owns it */
      const unsigned int cmask = __shfl_sync(0xffffffff, lane_mask, column);
      const int          cbase = __shfl_sync(0xffffffff, excl,    column);

      if(has) {
        int popc_unused;
        const int row = find_nth_set_bit(cmask, w - cbase, popc_unused);
        const int p = p0 + row;
        const int q = q0 + column;
        const int energy2 = Energy(H,S_STRIDE(length),i,j,q,p, ci,
                      cread,
                      S,pair_,P,
                      TerminalAU,ninio2,
                      P->bulge,P->internal_loop,lxc,
                      P->mismatchI,
                      P->mismatch1nI,
                      P->mismatch23I,
                      P->stack,
                      P->int11,
                      P->int21,
                      P->int22);
        acc = MIN2(acc,energy2);
      }
    }
    energy = MIN2(energy, acc);
    /* lane l takes plane u = LY_U0 + l of G: the generic loops, as IntLoop_X() computes them */
    if(lane < LY_NU && !(P->noGUclosure && (ci.type == 3 || ci.type == 4))) {
      const int g = ly_G[(size_t)lane * ly_rt + row_off_H[H] + (size_t)j];
      if(g < INF) {
        const int e = g + P->internal_loop[lane + LY_U0] + P->mismatchI[ci.type][ci.si1][ci.sj1];
        energy = MIN2(energy, e);
      }
    }
  }

  /* minimum over the warp; diverged lanes have to converge before the shuffles */
  __syncwarp();
#pragma unroll
  for(int off = 16; off > 0; off >>= 1) {
    /* not an argument of MIN2(): a macro would evaluate the shuffle twice in some lanes */
    const int other = __shfl_down_sync(0xffffffff, energy, off);

    energy = MIN2(energy, other);
  }

  if(lane == 0) energy_min[row_off_H[H]+j] = energy;
}
