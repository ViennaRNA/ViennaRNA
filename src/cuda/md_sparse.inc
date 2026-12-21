/* sparse multiloop decomposition: candidate split points from per-column lists, and a row scan */

/*
 *  With A(i,k-1) row i's fML without the split term and fML(k,j) final,
 *    DMLi(i,j) = min(up_ml(j) ? DMLi(i,j-1) + MLbase : INF,
 *                    min over candidates k of A(i,k-1) + fML(k,j))
 *  (k,j) is a candidate unless up_ml(k) and fML(k,j) >= fML(k+1,j) + MLbase, or
 *  up_ml(j) and fML(k,j) >= fML(k,j-1) + MLbase: a dominated split is reached at no
 *  higher energy through its neighbour and an unpaired base.
 *
 *  DMLi(i,j) equals the split term min over k of fML(i,k-1) + fML(k,j) that
 *  mfe_multibranch_m2_fast() of the library computes:
 *  - A in place of fML on the left. A >= fML, so no sum is lower. A structure with two
 *    or more stems in [i,j] can be split directly after its first stem; its left part
 *    then has one stem and no unpaired base after it, which A(i,k-1) covers, and its
 *    right part costs fML(k,j).
 *  - The scan term adds an unpaired j to a structure with two or more stems in [i,j-1],
 *    which is one of the structures of the split term of (i,j).
 *  - A split dropped for the second reason costs A(i,k-1) + fML(k,j-1) + MLbase, which
 *    is not below DMLi(i,j-1) + MLbase. One dropped for the first reason costs
 *    A(i,k-1) + MLbase + fML(k+1,j) >= A(i,k) + fML(k+1,j), the split at k + 1; this
 *    repeats until a candidate or the second reason is reached.
 *  The argument needs stems whose energy does not depend on their neighbours and
 *  unpaired bases that are allowed everywhere: dangle models 0 and 2 without
 *  constraints, which is what vrna_cuda_engine_supports() accepts.
 */

/*
 *  One append-only list of (k, fML(k,j)) per record and column j. Rows run in descending
 *  i, so row k appends at most one entry per column, after its values are final. The
 *  entries hold the values of the fML triangle as md_close_row_cell() stores them. The
 *  candidate test reads row buffers only, never the triangle. A list that would exceed
 *  its capacity is marked -1 and its column is computed by the dense loop.
 */
static int*                d_sp_len  = NULL;   /* entries per (record, column), or -1 */
static int*                d_sp_k    = NULL;   /* entry k */
static int*                d_sp_v    = NULL;   /* entry fML(k,j) */
static int*                d_sp_prev = NULL;   /* triangle values of the previous row */
static size_t*             d_sp_col  = NULL;   /* slot prefix over columns 0..maxlen+1 */
static int*                d_sp_cap  = NULL;   /* capacity per column 0..maxlen */
static size_t*             d_sp_base = NULL;   /* per-record start in the entry arrays */
static int                 g_sp_on   = 0;      /* lists are allocated for this chunk */
static size_t              g_sp_entries = 0;   /* slots in the entry arrays */

extern "C" int vrna_cuda_hp_mb_mlbase(void);   /* hp_mb_loop.cu */
/* hp_mb_loop.cu */
extern "C" void vrna_cuda_hp_mb_md_sparse_buffers(const char **up_ml_ok, const size_t **seq_off_H);

/* list capacity of column j is min(j, ceil(MD_SP_RHO * j) + 8) */
#define MD_SP_RHO 0.25

static size_t
md_sparse_cap(const int j)
{
  if (j <= 0) return 0;
  const size_t c = (size_t)ceil(MD_SP_RHO * (double)j) + 8;
  return c < (size_t)j ? c : (size_t)j;
}

/*
 * bytes md_sparse_alloc() takes per record for its own length; with
 * md_sparse_bytes_at_lmax() not less than what it allocates
 */
static size_t
md_sparse_bytes_per_file(const int length)
{
  if (length <= 0) return 0;
  static thread_local int    last_len   = -1;   /* asked once per record */
  static thread_local size_t last_bytes = 0;
  if (length == last_len) return last_bytes;
  size_t slots = 0;
  for (int j = 0; j <= length; j++) slots += md_sparse_cap(j);
  const size_t entries = slots * 2 * sizeof(int);
  last_len   = length;
  last_bytes = entries + (size_t)(length + 1) * 2 * sizeof(int) + 2 * sizeof(size_t);
  return last_bytes;
}

/* bytes of the column tables d_sp_col and d_sp_cap, sized once for the longest record */
static size_t
md_sparse_bytes_at_lmax(const int lmax)
{
  return (size_t)(lmax + 2) * (sizeof(size_t) + sizeof(int));
}

/* allocate the lists of one chunk; row_off_H is the host copy of the row offsets */
static void
md_sparse_alloc(const int nfiles, const size_t* row_off_H)
{
  g_sp_on = 0;
  int maxlen = 0;
  for (int H = 0; H < nfiles; H++) {
    const int len_H = (int)(row_off_H[H+1] - row_off_H[H]) - 1;
    if (len_H > maxlen) maxlen = len_H;
  }
  size_t *col  = (size_t *) vrna_alloc(sizeof(size_t) * (size_t)(maxlen + 2));
  int    *cap  = (int *) vrna_alloc(sizeof(int) * (size_t)(maxlen + 1));
  size_t *base = (size_t *) vrna_alloc(sizeof(size_t) * (size_t)(nfiles + 1));
  col[0] = 0;
  for (int j = 0; j <= maxlen; j++) {
    cap[j]   = (int)md_sparse_cap(j);
    col[j+1] = col[j] + md_sparse_cap(j);
  }
  base[0] = 0;
  for (int H = 0; H < nfiles; H++) {
    const int len_H = (int)(row_off_H[H+1] - row_off_H[H]) - 1;
    base[H+1] = base[H] + col[len_H + 1];
  }
  g_sp_entries = base[nfiles];

  DEVICE_ALLOC(&d_sp_col, sizeof(size_t) * (size_t)(maxlen + 2));
  DEVICE_ALLOC(&d_sp_cap, sizeof(int) * (size_t)(maxlen + 1));
  DEVICE_ALLOC(&d_sp_base, sizeof(size_t) * (size_t)(nfiles + 1));
  DEVICE_UPLOAD(d_sp_col,  col,  sizeof(size_t) * (size_t)(maxlen + 2));
  DEVICE_UPLOAD(d_sp_cap,  cap,  sizeof(int) * (size_t)(maxlen + 1));
  DEVICE_UPLOAD(d_sp_base, base, sizeof(size_t) * (size_t)(nfiles + 1));
  free(col); free(cap); free(base);

  const size_t ne = g_sp_entries ? g_sp_entries : 1;
  DEVICE_ALLOC(&d_sp_k, sizeof(int) * ne);
  DEVICE_ALLOC(&d_sp_v, sizeof(int) * ne);
  DEVICE_ALLOC(&d_sp_len, sizeof(int) * g_row_total);
  DEVICE_ALLOC(&d_sp_prev, sizeof(int) * g_row_total);
  if (vrna_cuda_arena_counting()) return;

  gpuErrchk( cudaMemset(d_sp_len,  0, sizeof(int) * g_row_total) );
  {
    /* the first row has no previous row */
    int *h = (int *) vrna_alloc(sizeof(int) * g_row_total);
    for (size_t t = 0; t < g_row_total; t++) h[t] = INF;
    DEVICE_UPLOAD(d_sp_prev, h, sizeof(int) * g_row_total);
    free(h);
  }
  g_sp_on = 1;
}

/* free the lists of the chunk */
static void
md_sparse_free(void)
{
  if (d_sp_len)  { DEVICE_FREE(d_sp_len);  d_sp_len  = NULL; }
  if (d_sp_k)    { DEVICE_FREE(d_sp_k);    d_sp_k    = NULL; }
  if (d_sp_v)    { DEVICE_FREE(d_sp_v);    d_sp_v    = NULL; }
  if (d_sp_prev) { DEVICE_FREE(d_sp_prev); d_sp_prev = NULL; }
  if (d_sp_col)  { DEVICE_FREE(d_sp_col);  d_sp_col  = NULL; }
  if (d_sp_cap)  { DEVICE_FREE(d_sp_cap);  d_sp_cap  = NULL; }
  if (d_sp_base) { DEVICE_FREE(d_sp_base); d_sp_base = NULL; }
  g_sp_on = 0;
}

/* the value md_close_row_cell() stores in the triangle at (i,jj) */
__device__ inline int
md_sp_tri_value(const int* __restrict__ energy_min, const int* __restrict__ dml,
                const size_t o, const int i, const int jj, const int turn)
{
  if (jj < i + turn + 1) return INF;
  const int e = energy_min[o + jj];
  if (jj - i - turn - 1 >= turn + 1) {
    const int d = dml[o + jj];
    return d < e ? d : e;
  }
  return e;
}

/* load entry s + lane of the n-entry list at slot at; returns whether the entry exists */
__device__ __forceinline__ int
md_sp_step(const int* __restrict__ sp_k, const int* __restrict__ sp_v,
           const size_t at, const int n, const int s, const int lane, int &k, int &v)
{
  const int ok = s + lane < n;
  if (ok) { k = sp_k[at + s + lane]; v = sp_v[at + s + lane]; }
  return ok;
}

/*
 *  test every cell (i_row, j) of a closed row and append the candidates; one thread per
 *  cell, so each column receives at most one append per row
 */
__global__ void
md_sparse_append_kernel(const int nfiles, const int i_row, const int turn, const int mlbase,
                        const int* __restrict__ energy_min, const int* __restrict__ dml,
                        int* __restrict__ sp_prev, int* __restrict__ sp_len,
                        int* __restrict__ sp_k, int* __restrict__ sp_v,
                        const int* __restrict__ sp_cap,
                        const size_t* __restrict__ sp_col, const size_t* __restrict__ sp_base,
                        const size_t* __restrict__ row_off_H, const size_t* __restrict__ size_off_H,
                        const size_t total,
                        const char* __restrict__ up_ml_ok, const size_t* __restrict__ seq_off_H)
{
  const size_t m = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (m >= total) return;
  const int H = flatten_index_to_H(m, size_off_H, nfiles);
  const long long mj = (long long)m - (long long)size_off_H[H];
  const int i = i_row;
  const int j = (int)mj + i + turn + 1;
  const size_t o = row_off_H[H];

  const int v  = md_sp_tri_value(energy_min, dml, o, i, j,     turn);
  const int vr = md_sp_tri_value(energy_min, dml, o, i, j - 1, turn);   /* fML(i, j-1)  */
  const int vl = sp_prev[o + j];                                        /* fML(i+1, j)  */
  sp_prev[o + j] = v;

  if (v >= INF/2) return;

  const int upk = up_ml_ok[seq_off_H[H] + i] != 0;
  const int upj = up_ml_ok[seq_off_H[H] + j] != 0;
  const int domL = upk && vl < INF/2 && v >= vl + mlbase;
  const int domR = upj && vr < INF/2 && v >= vr + mlbase;
  if (domL || domR) return;

  int n = sp_len[o + j];
  if (n < 0) return;                                   /* already overflowed */
  if (n >= sp_cap[j]) {
    sp_len[o + j] = -1;
    return;
  }
  const size_t at = sp_base[H] + sp_col[j] + (size_t)n;
  sp_k[at] = i;
  sp_v[at] = v;
  sp_len[o + j] = n + 1;
}

/* launch md_sparse_append_kernel for row i */
static void
md_sparse_append(const int nfiles, const int i, const int turn, const size_t* size_off_H)
{
  if (!g_sp_on) return;
  const size_t total = size_off_H[nfiles];
  if (total == 0) return;
  const char *up_ml_ok; const size_t *seq_off_H;
  vrna_cuda_hp_mb_md_sparse_buffers(&up_ml_ok, &seq_off_H);
  const int nblocks = (int)((total + BLOCK_SIZE - 1) / BLOCK_SIZE);
  md_sparse_append_kernel<<<nblocks, BLOCK_SIZE, 0, ISSUE_STREAM>>>(nfiles, i, turn,
      vrna_cuda_hp_mb_mlbase(), d_energy_min, d_dml, d_sp_prev, d_sp_len, d_sp_k, d_sp_v,
      d_sp_cap, d_sp_col, d_sp_base,
      d_row_off_H, d_size_off_H, total, up_ml_ok, seq_off_H);
  gpuErrchk( cudaPeekAtLastError() );
}

/* sum of two energies, INF if either is, so a cell without decomposition is exactly INF */
__device__ __forceinline__ int
md_sp_add(const int a, const int b)
{
  return (a >= INF/2 || b >= INF/2) ? INF : a + b;
}

/* threads per cell: one warp */
#define MD_SP_LANES 32

/*
 *  best_out(i,j) = min over the candidates k of column j of fml_i(k-1) + fML(k,j); an
 *  overflowed column takes the minimum over all k from the triangle instead. No thread
 *  returns early because the warp reduction addresses every lane.
 */
__global__ void
md_sparse_cell_kernel(const int nfiles, const int turn,
                      const int* __restrict__ fml_i,
                      const int* __restrict__ fml_j,
                      const short* __restrict__ fml_j16, const int* __restrict__ fml_b,
                      const size_t* __restrict__ base_off_H, const size_t* __restrict__ colb_off,
                      const int* __restrict__ sp_len, const int* __restrict__ sp_k,
                      const int* __restrict__ sp_v,
                      const size_t* __restrict__ sp_col, const size_t* __restrict__ sp_base,
                      const size_t* __restrict__ tri_off_H, const size_t* __restrict__ row_off_H,
                      const size_t* __restrict__ side_off_H, const size_t total,
                      const int i,
                      int* __restrict__ best_out)
{
  const int       L    = MD_SP_LANES;
  const long long gtid = (long long)blockIdx.x * blockDim.x + threadIdx.x;
  const size_t    mm   = (size_t)(gtid / L);
  const int       lane = (int)(gtid % L);
  const int       live = mm < total;
  /* groups past total compute a cell and write nothing */
  const size_t    m    = live ? mm : total - 1;

  const int H  = flatten_index_to_H(m, side_off_H, nfiles);
  const int x  = (int)((long long)m - (long long)side_off_H[H]);
  const int j  = x + i + 2*(turn+1) + 1;
  const int lo = i + turn + 2;
  const size_t o = row_off_H[H];
  const int n  = sp_len[o + j];
  int best = INF;

  if (n >= 0) {
    const size_t at = sp_base[H] + sp_col[j];
    for (int s0 = 0; s0 < n; s0 += L) {
      int k = 0, b = INF;
      if (!md_sp_step(sp_k, sp_v, at, n, s0, lane, k, b)) continue;
      if (k < lo) continue;
      const int s = md_sp_add(fml_i[o + (size_t)(k - lo)], b);
      best = s < best ? s : best;
    }
  } else {
    /* overflowed column: dense loop over the triangle */
    const long long ij0 = Indx(i, j) + (turn + 1) + 1;
    if (fml_j16) {
      const size_t bcell = base_off_H[H] + colb_off[j];
      for (int y = lane; y <= x; y += L) {
        const int b = fml_decode(fml_j16, fml_b, tri_off_H[H] + (size_t)(ij0 + y),
                                 bcell + (size_t)((unsigned)(lo + y - 1) / FML_BLK));
        const int s = md_sp_add(fml_i[o + (size_t)y], b);
        best = s < best ? s : best;
      }
    } else {
      for (int y = lane; y <= x; y += L) {
        const int s = md_sp_add(fml_i[o + (size_t)y], fml_j[tri_off_H[H] + (size_t)(ij0 + y)]);
        best = s < best ? s : best;
      }
    }
  }
  for (int off = L / 2; off > 0; off >>= 1) {
    const int other = __shfl_down_sync(0xffffffffu, best, off, L);
    best = other < best ? other : best;
  }
  if (lane == 0 && live) best_out[o + j] = best;
}

/* threads per record in the row scan */
#define MD_SP_SCAN_T 256

/* (c1,b1) becomes the map (c1,b1) followed by (c2,b2), where (c,b) is x -> min(x + c, b) */
__device__ __forceinline__ void
md_sp_compose(int &c1, int &b1, const int c2, const int b2)
{
  const int nb = md_sp_add(b1, c2);
  b1 = nb < b2 ? nb : b2;
  c1 = md_sp_add(c1, c2);
}

/*
 *  DMLi(i,j) = min(DMLi(i,j-1) + c_j, best_j) along the row as a parallel prefix, one block
 *  per record, with c_j = MLbase where j may be unpaired and INF elsewhere. The maps
 *  x -> min(x + c, b) compose associatively: (c1,b1) then (c2,b2) is (c1+c2, min(b1+c2, b2)).
 */
__global__ void
md_sparse_scan_kernel(const int nfiles, const int turn, const int mlbase,
                      int* __restrict__ dml,                   /* in: best_j, out: DMLi */
                      const size_t* __restrict__ tri_off_H, const size_t* __restrict__ row_off_H,
                      const size_t* __restrict__ side_off_H, const int i,
                      const char* __restrict__ up_ml_ok, const size_t* __restrict__ seq_off_H)
{
  __shared__ int sc[MD_SP_SCAN_T], sb[MD_SP_SCAN_T];
  const int H = blockIdx.x, t = threadIdx.x;
  if (H >= nfiles) return;
  const long long width = (long long)side_off_H[H+1] - (long long)side_off_H[H];
  if (width <= 0) return;                         /* uniform across the block */
  const int    j0  = i + 2*(turn+1) + 1;
  const size_t o   = row_off_H[H];
  const size_t sq  = seq_off_H[H];
  const long long per = (width + MD_SP_SCAN_T - 1) / MD_SP_SCAN_T;
  const long long x0  = (long long)t * per;
  const long long x1  = (x0 + per < width) ? x0 + per : width;

  /* the segment of this thread as one map */
  int c = 0, b = INF;
  for (long long x = x0; x < x1; x++) {
    const int j  = (int)x + j0;
    const int cj = up_ml_ok[sq + j] ? mlbase : INF;
    md_sp_compose(c, b, cj, dml[o + j]);
  }
  sc[t] = c; sb[t] = b;
  __syncthreads();
  /* inclusive prefix (Hillis-Steele) over the segments */
  for (int off = 1; off < MD_SP_SCAN_T; off <<= 1) {
    int pc = 0, pb = INF;
    const int have = (t >= off);
    if (have) { pc = sc[t - off]; pb = sb[t - off]; }
    __syncthreads();
    if (have) {
      md_sp_compose(pc, pb, sc[t], sb[t]);
      sc[t] = pc; sb[t] = pb;
    }
    __syncthreads();
  }
  /* DMLi just before this segment is the b of the prefix map, applied to INF */
  int xv = (t == 0) ? INF : sb[t - 1];
  for (long long x = x0; x < x1; x++) {
    const int j  = (int)x + j0;
    const int cj = up_ml_ok[sq + j] ? mlbase : INF;
    const int s  = md_sp_add(xv, cj);
    const int bj = dml[o + j];
    xv = s < bj ? s : bj;
    dml[o + j] = xv;
  }
}

/* the multiloop decomposition of one row: candidate cells, then the row scan */
static void
md_sparse_md(const int nfiles, const int i, const int turn, const int* fml_i, const size_t total)
{
  const char *up_ml_ok; const size_t *seq_off_H;
  vrna_cuda_hp_mb_md_sparse_buffers(&up_ml_ok, &seq_off_H);
  if (total == 0) return;
  {
    const size_t nthreads = total * (size_t)MD_SP_LANES;
    const int    bs       = 256;
    const int    nb       = (int)((nthreads + bs - 1) / bs);
    md_sparse_cell_kernel<<<nb, bs, 0, ISSUE_STREAM>>>(nfiles, turn, fml_i, d_fml_j,
        d_fml_j16, d_fml_b, d_base_off_H, d_colb_off, d_sp_len, d_sp_k, d_sp_v, d_sp_col,
        d_sp_base, d_tri_off_H, d_row_off_H, d_side_off_H, total, i, d_dml);
    gpuErrchk( cudaPeekAtLastError() );
  }
  md_sparse_scan_kernel<<<nfiles, MD_SP_SCAN_T, 0, ISSUE_STREAM>>>(nfiles, turn,
                                                                   vrna_cuda_hp_mb_mlbase(),
      d_dml, d_tri_off_H, d_row_off_H, d_side_off_H,
      i, up_ml_ok, seq_off_H);
  gpuErrchk( cudaPeekAtLastError() );
}
