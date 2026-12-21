/*
 *  per-cell bodies of the hairpin and multibranch kernels in hp_mb_loop.cu
 *
 *  Each function computes cell m of a batched row. The cells of all
 *  sequences are laid end to end: size_off_H[H] is the first cell of
 *  sequence H, and row_off_H[H] + j addresses column j of sequence H in a
 *  row buffer.
 */

/* hairpin energy, multibranch closing energy, stem energy and pair gate of one cell */
__device__ inline void
hp_mb_3p_cell(const int nfiles, const int i_row, const int turn, const int length,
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
                 const size_t* __restrict__ size_off_H, const size_t total,
               const long long m) {
  if((size_t)m >= total) return;
  const int H = flatten_index_to_H((size_t)m, size_off_H, nfiles);
  const int i = i_row;
  const long long mj = (long long)m - (long long)size_off_H[H];
  const int j = mj + i+turn+1;

  const short* S_H   = &S[seq_off_H[H]];
  const char*  seq_H = &seq[seq_off_H[H]];
  const int ij = Indx2(i,j);
  const unsigned int* Hccc_mb    = &hccc_mb[hc2_off_H[H]];
  const unsigned int* Hccc_mbenc = &hccc_mbenc[hc2_off_H[H]];

  /* gate: bit 0 set when (i,j) may pair in any context, bit 1 when it is a GU pair */
  gate_row[row_off_H[H]+j] = (char)(Hc2(ij,&hccc_any[hc2_off_H[H]])
                                 | (Hc2(ij,&hccc_gu [hc2_off_H[H]]) << 1));

  /* rtype[] takes the raw pair type; the hairpin and stem energies take type 0 as 7 */
  const int raw_type = (int)Ptype2(S_H,pair,i,j);
  int type = raw_type;
  if(type == 0) type = 7;

  /* hairpin energy, without hard constraints; they are applied where it is read */
  {
    const int u = j-i-1;
    energy_hp_row[row_off_H[H]+j] =
      E_Hairpin_device(u, type, S_H[i+1], S_H[j-1], &seq_H[i-1], P);
  }

  /* multibranch closing energy as in vrna_mfe_multibranch_loop_fast(), 0 if not allowed */
  {
    int decomp = 0;
    if(Hc2(ij,Hccc_mb)){
      int tt = P->rtype[raw_type];
      if(tt == 0) tt = 7;
      /* dangle model 2 adds the two enclosed neighbours, model 0 a bare stem */
      const int md2 = (P->dangles == 2);
      decomp = E_MLstem_device(tt, md2 ? S_H[j-1] : -1, md2 ? S_H[i+1] : -1, P)
               + P->MLclosing;
    }
    energy_mb_row[row_off_H[H]+j] = decomp;
  }

  /* (i,j) as a stem of a multibranch loop, as in extend_fm_3p() */
  {
    int e00 = INF;
    if(Hc2(ij,Hccc_mbenc)){
      /* i == 1 wraps to the last base of this sequence, not of the longest in the batch */
      const int length_H = len_H[H];
      const short s_i1 = (i==1) ? S_H[length_H] : S_H[i-1];
      const int md2 = (P->dangles == 2);
      e00 = E_MLstem_device(type, md2 ? s_i1 : -1, md2 ? S_H[j+1] : -1, P);
    }
    energy_3p00_row[row_off_H[H]+j] = e00;
  }
}

/* c[ij] of one cell from its hairpin, multibranch and internal loop candidates */
__device__ inline void
new_c_cell(const int nfiles, const int i_row, const int turn, const int noGUclosure,
             const int*  __restrict__ energy_min2,
             const int*  __restrict__ energy_hp_row,
             const int*  __restrict__ energy_mb_row,
             const char* __restrict__ gate_row,
             const int*  __restrict__ dml1,
             const size_t* __restrict__ seq_off_H,
                   int*  __restrict__ new_e,
             const size_t* __restrict__ row_off_H,
             const size_t* __restrict__ size_off_H, const size_t total,
            const long long m) {
  if((size_t)m >= total) return;
  const int H = flatten_index_to_H((size_t)m, size_off_H, nfiles);
  const int i = i_row;
  const long long mj = (long long)m - (long long)size_off_H[H];
  const int j = mj + i+turn+1;
  const size_t o = row_off_H[H];

  const unsigned char gate = (unsigned char)gate_row[o+j];
  /* pair not allowed */
  if(!(gate & 1)) { new_e[o+j] = INF; return; }

  int new_c = energy_min2[o+j];
  if(!(((gate & 2) != 0) && noGUclosure)) {
    const int hp = energy_hp_row[o+j];
    if(hp < new_c) new_c = hp;
    /* at the left edge this is a cell of the diagonal band, which holds INF */
    const int d1 = dml1[o+(j-1)];
    if(d1 != INF) {
      const int e_mb = d1 + energy_mb_row[o+j];
      if(e_mb < new_c) new_c = e_mb;
    }
  }

  new_e[o+j] = new_c;
}
