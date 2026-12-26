/*
 *  the fML row scan, as a device function run by one block per sequence
 *
 *  Row i obeys fML[j] = min(a[j], fML[j-1] + c[j]). The block composes these
 *  min-plus maps with an inclusive Hillis-Steele scan, TW columns at a time,
 *  in the caller's shared arrays sa and sc, carrying the last value onward.
 *
 *  The row computed here is fML without its split term: a[j] holds the stem (i,j)
 *  and fML(i+1,j) + MLbase, and fML[j-1] is the value of this scan, not the final
 *  one. E_ml_stems_fast() of the library extends the final fML(i,j-1), which may be
 *  a split. That case is the scan term of DMLi in md_sparse.inc, and
 *  md_close_row_cell() stores the minimum of both rows, which is the fML of the
 *  library.
 */

template<int TW>
__device__ inline void
fml_scan_block(const int nfiles, const int i_row, const int turn,
                const int*  __restrict__ new_e,
                const int*  __restrict__ e3p00,
                const int*  __restrict__ fml_prev,
                const char* __restrict__ up_ml_ok,
                const cuda_hp_param_t* __restrict__ P,
                      int*  __restrict__ energy_min,
                const size_t* __restrict__ row_off_H,
                const size_t* __restrict__ seq_off_H,
                const size_t* __restrict__ size_off_H,
               const int H, int* sa, int* sc) {
  const int i = i_row;
  const long long width = (long long)size_off_H[H+1] - (long long)size_off_H[H];
  if(width <= 0) return;
  const size_t o  = row_off_H[H];
  const size_t so = seq_off_H[H];
  const int j0     = i + turn + 1;
  const int MLbase = P->MLbase;
  const int en_i   = up_ml_ok[so + (size_t)i] ? MLbase : INF;

  /* fML[j0 - 1] is INF at the diagonal */
  int carry = INF;
  const int t = threadIdx.x;

  for(long long base = 0; base < width; base += TW) {
    const long long k = base + t;
    int a = INF, c = 0;                   /* identity, for lanes past the end */
    if(k < width) {
      const int j = j0 + (int)k;
      /* both operands of each sum are tested for INF, as extend_fm_3p() tests c[ij] */
      const int c_term = fml_tadd(new_e[o+j], e3p00[o+j]);
      const int e3     = fml_tadd((j == i + turn + 1) ? INF : fml_prev[o+j], en_i);
      a = fml_tmin(c_term, e3);
      c = up_ml_ok[so + (size_t)j] ? MLbase : INF;
    }
    sa[t] = a; sc[t] = c;
    __syncthreads();

    /* inclusive scan; the left operand is the earlier segment */
    for(int d = 1; d < TW; d <<= 1) {
      int na = sa[t], nc = sc[t];
      if(t >= d) {
        na = fml_tmin(sa[t], fml_tadd(sa[t-d], sc[t]));
        nc = fml_tadd(sc[t-d], sc[t]);
      }
      __syncthreads();
      sa[t] = na; sc[t] = nc;
      __syncthreads();
    }

    if(k < width) {
      const int j = j0 + (int)k;
      energy_min[o+j] = fml_tmin(sa[t], fml_tadd(carry, sc[t]));
    }
    const long long rem  = width - base;
    const int       last = (int)((rem < TW) ? (rem - 1) : (TW - 1));
    const int nextcarry  = fml_tmin(sa[last], fml_tadd(carry, sc[last]));
    __syncthreads();          /* all lanes read before the next tile overwrites them */
    carry = nextcarry;
  }
}

