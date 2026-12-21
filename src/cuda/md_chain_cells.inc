/* per-cell bodies shared by the kernels of modular_decomposition.cu; m is the flat thread index */

/* store the final fML value v of cell (i,j) of record H in the 16-bit triangle */
__device__ inline void
pack_fml_value(const int v, const int H, const int i, const int j,
                      short* __restrict__ fml_j16,
                      int* __restrict__ fml_b,
                const size_t* __restrict__ tri_off_H,
                const size_t* __restrict__ base_off_H, const size_t* __restrict__ colb_off) {
  const size_t t  = tri_off_H[H] + Indx(i,j);

  if(v == INF) { fml_j16[t] = FML_INF16; return; }

  const size_t bidx = fml_bidx(base_off_H, colb_off, H, j, i);
  int b = fml_b[bidx];
  if(b == FML_BASE_UNSET) {
    /* first finite entry of this block; within a row each thread owns its (column, block) */
    fml_b[bidx] = b = v;
  }
  const long long d = (long long)v - (long long)b;
  /*
   *  an offset outside 16 bits stops the run instead of wrapping; __trap() is not compiled
   *  out by NDEBUG. vrna_cuda_fml_int16_vet_params() declines the encoding on the host for
   *  parameter sets that could get here, but its bound counts stacking energies only
   */
  if(d > 32766 || d < -32766)
    __trap();
  fml_j16[t] = (short)d;
}

/*
 *  close cell m of row i_row, one thread per cell of the size range
 *
 *  fml_prev receives min(energy_min, dml). The triangle receives the same value in the
 *  side range (mj >= turn + 1) and energy_min alone below it, where dml is INF. The two
 *  differ only where energy_min exceeds INF, and the triangle must keep that value.
 */
__device__ inline void
md_close_row_cell(const int nfiles, const int i_row, const int turn,
                  const int* __restrict__ energy_min,
                  const int* __restrict__ dml,
                        int* __restrict__ fml_prev,
                  const size_t* __restrict__ row_off_H,
                  const size_t* __restrict__ size_off_H, const size_t total,
                  const long long m,
                  /* row-major staging buffer that md_flush_rows_kernel copies to the triangle */
                        int* __restrict__ stage) {
  if((size_t)m >= total) return;
  const int H = flatten_index_to_H((size_t)m, size_off_H, nfiles);
  /* mj is the position in the row, including the column shift of this launch */
  const long long mj = (long long)m - (long long)size_off_H[H];
  const int i = i_row;
  const int j = mj + i+turn+1;
  const size_t o = row_off_H[H];

  const int e  = energy_min[o+j];
  const int d  = dml[o+j];
  const int mn = (e < d) ? e : d;

  /* the band cell (i, i + turn) is not written, its readers treat it as INF */
  fml_prev[o+j] = mn;

  stage[o+j] = (mj >= turn+1) ? mn : e;
}
