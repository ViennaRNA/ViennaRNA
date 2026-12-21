/*
 *  Interior loops from a carried table, after Lyngso et al.
 *
 *  A generic interior loop (short side >= 2, not 2x2, 2x3, 3x2) with u = u1 + u2 costs
 *    internal_loop[u] + mismatchI[type][S(i+1)][S(j-1)]                          (outer)
 *  + mismatchI[type_2][S(q+1)][S(p-1)] + MIN2(max_ninio, |u1-u2| ninio) + c(p,q)   (inner)
 *  The inner part depends on (i,j) through u1 - u2 only. Its minimum G(i,j,u),
 *  u = LY_U0..MAXLOOP, is G(i+1,j-1,u-2) or an entry new at (i,j): short side exactly 2,
 *  or 3x3, 3x4, 4x3. G is kept for every column j > i of a row.
 *
 *  This gives the energies of vrna_E_internal() for these loops: the loop from (i,j) to
 *  (p,q) with sides (u1,u2) and the loop from (i+1,j-1) to (p,q) with sides (u1-1,u2-1)
 *  have the same inner part, and the second is generic unless the first is one of the
 *  new entries. The carried value is taken whenever j - 1 > i + 1, without a test that
 *  i+1 and j-1 may stay unpaired: vrna_cuda_engine_supports() declines fold compounds
 *  with constraints. Loops with u < LY_U0 or a side below 2, and 2x2, 2x3, 3x2, are
 *  enumerated by int_loop_warp_cell_r().
 */

#ifndef LY_U0                                     /* also defined by int_loop_cell.inc */
#define LY_U0   6
#define LY_NU   (MAXLOOP - LY_U0 + 1)            /* 25 planes: u = 6..30 */
#endif

static int*                d_ly_G[2] = { NULL, NULL };   /* [LY_NU][g_row_total], by row parity */
static int*                d_ly_E    = NULL;  /* [32][g_row_total], e(k,l) in slot k & 31 */


/* record lengths and the device's resident-thread capacity, for the grid of a row */
static int*  g_ly_len   = NULL;
static int   g_ly_n     = 0, g_ly_lmax = 0;
static long  g_ly_cap   = 0;

static long
ly_capacity(void)
{
  if (g_ly_cap == 0) {
    int dev = 0, sms = 0, tps = 0;
    if ((cudaGetDevice(&dev) != cudaSuccess) ||
        (cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, dev) != cudaSuccess) ||
        (cudaDeviceGetAttribute(&tps, cudaDevAttrMaxThreadsPerMultiProcessor,
                                dev) != cudaSuccess)) {
      cudaGetLastError();
      sms = tps = 0;   /* the capacity is unknown */
    }
    g_ly_cap = (long)sms * (long)tps;
    if (g_ly_cap <= 0) g_ly_cap = 1;
  }
  return g_ly_cap;
}

__global__ void
ly_fill_kernel(int* __restrict__ a, const size_t n)
{
  const size_t m = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (m < n) a[m] = INF;
}

/* allocate the two row buffers of G and the e ring */
static void
ly_alloc(const int nfiles, const size_t* row_off_H)
{
  const size_t n = (size_t)LY_NU * g_row_total;
  for (int b = 0; b < 2; b++) {
    DEVICE_ALLOC(&d_ly_G[b], sizeof(int) * (n ? n : 1));
    if (n && !vrna_cuda_arena_counting()) {
      ly_fill_kernel<<<(unsigned)((n + 255) / 256), 256>>>(d_ly_G[b], n);
      gpuErrchk( cudaPeekAtLastError() );
    }
  }
  {
    const size_t ne = (size_t)32 * g_row_total;
    DEVICE_ALLOC(&d_ly_E, sizeof(int) * (ne ? ne : 1));
    if (ne && !vrna_cuda_arena_counting()) {
      ly_fill_kernel<<<(unsigned)((ne + 255) / 256), 256>>>(d_ly_E, ne);
      gpuErrchk( cudaPeekAtLastError() );
    }
  }
  free(g_ly_len); g_ly_len = (int *) vrna_alloc(sizeof(int) * (nfiles > 0 ? nfiles : 1));
  g_ly_n = nfiles; g_ly_lmax = 0;
  for (int H = 0; H < nfiles; H++) {
    g_ly_len[H] = (int)(row_off_H[H + 1] - row_off_H[H]) - 1;
    if (g_ly_len[H] > g_ly_lmax) g_ly_lmax = g_ly_len[H];
  }
}

static void
ly_free(void)
{
  for (int k = 0; k < 2; k++) if (d_ly_G[k]) { DEVICE_FREE(d_ly_G[k]); d_ly_G[k] = NULL; }
  if (d_ly_E) { DEVICE_FREE(d_ly_E); d_ly_E = NULL; }
}

/* pair type of (a,b) with 0 promoted to 7, as cell_invariants() */
__device__ __forceinline__ int
ly_type(const unsigned int* __restrict__ S, const char* __restrict__ pair_, const int H,
        const int s_stride,
        const int a, const int b)
{
  const unsigned char t = Ptype(S, pair_, H, s_stride, a, b);
  return (t == 0) ? 7 : (int)t;
}

/* the reader of c in the ring */
__device__ __forceinline__ c_ring_reader
ly_reader(const int* ring, const size_t stride, const size_t o)
{
  c_ring_reader r; r.base = ring + o; r.stride = stride; return r;
}

/*
 *  The part of an entry that is independent of the closing pair:
 *    e(k,l) = c(k,l) + mismatchI[rtype(type(k,l))][S(l+1)][S(k-1)]
 *  INF where the hard constraints forbid (k,l), c is INF or noGUclosure rejects the pair.
 */
__device__ __forceinline__ int
ly_entry(const int k, const int l, const int H, const int s_stride, const c_ring_reader& cr,
         const unsigned int* __restrict__ hc_H, const cuda_param_t* __restrict__ P,
         const char* __restrict__ pair_, const unsigned int* __restrict__ S)
{
  if (!Hc(Indx(k, l), hc_H)) return INF;
  const int c = cr(k, l);
  if (c >= INF) return INF;
  const int t2 = P->rtype[ly_type(S, pair_, H, s_stride, k, l)];
  if (P->noGUclosure && (t2 == 3 || t2 == 4)) return INF;
  return c + P->mismatchI[t2][unpack(S, H, s_stride, l + 1)][unpack(S, H, s_stride, k - 1)];
}

/*
 *  Lower g by the entry (u1,u2) of G(i,j): the loop from (i,j) to (k,l), k = i + u1 + 1,
 *  l = j - u2 - 1. e(k,l) is read from the ring Er.
 */
__device__ __forceinline__ void
ly_fresh(const int u1, const int u2, const int i, const int j, const int H, const size_t o,
         const int s_stride, const c_ring_reader& cr, const unsigned int* __restrict__ hc_H,
         const cuda_param_t* __restrict__ P,
         const char* __restrict__ pair_, const unsigned int* __restrict__ S,
         const size_t row_total, const int* Er, int& g)
{
  const int k = i + u1 + 1, l = j - u2 - 1;
  if (l - k < 1) return;
  const int e = Er[(size_t)(k & 31) * row_total + o + (size_t)l];
  if (e >= INF) return;
  const int d = u1 > u2 ? u1 - u2 : u2 - u1;
  const int v = e + MIN2(P->max_ninio, d * P->ninio2);
  if (v < g) g = v;
}

/*
 *  Plane u of G at (i,j): the value carried from (i+1,j-1) and the entries new at this
 *  cell. Er is the e ring, e(k,l) at (k & 31) * row_total + o + l.
 */
__device__ __forceinline__ int
ly_carry_u(const int u, const int i, const int j, const int H, const size_t o, const int s_stride,
           const int carry_ok, const c_ring_reader& cr, const unsigned int* __restrict__ hc_H,
           const cuda_param_t* __restrict__ P,
           const char* __restrict__ pair_, const unsigned int* __restrict__ S,
           const size_t row_total, const int* __restrict__ Gp, const int* Er)
{
  int g = INF;
  if (carry_ok && u - 2 >= LY_U0)
    g = Gp[(size_t)(u - 2 - LY_U0) * row_total + (o + (size_t)(j - 1))];
  /* new at (i,j): (2,u-2) and (u-2,2), (3,3) for u = 6, (3,4) and (4,3) for u = 7 */
  ly_fresh(2, u - 2, i, j, H, o, s_stride, cr, hc_H, P, pair_, S, row_total, Er, g);
  if (u - 2 != 2)
    ly_fresh(u - 2, 2, i, j, H, o, s_stride, cr, hc_H, P, pair_, S, row_total, Er, g);
  if (u == 6)
    ly_fresh(3, 3, i, j, H, o, s_stride, cr, hc_H, P, pair_, S, row_total, Er, g);
  if (u == 7) {
    ly_fresh(3, 4, i, j, H, o, s_stride, cr, hc_H, P, pair_, S, row_total, Er, g);
    ly_fresh(4, 3, i, j, H, o, s_stride, cr, hc_H, P, pair_, S, row_total, Er, g);
  }
  return g;
}

/*
 *  Store e(i+1,j) in the ring. Row i+1 of c is complete when row i is computed, and the
 *  carry of row i reads the e rows i+3..i+29 only, never the row it writes.
 */
__device__ __forceinline__ void
ly_entry_store(int* Er, const int i, const int j, const int H, const size_t o,
               const int s_stride, const c_ring_reader& cr, const unsigned int* __restrict__ hc_H,
               const cuda_param_t* __restrict__ P, const char* __restrict__ pair_,
               const unsigned int* __restrict__ S, const size_t row_total)
{
  const int k = i + 1;
  if (!Er || j <= k) return;
  Er[(size_t)(k & 31) * row_total + o + (size_t)j] = ly_entry(k, j, H, s_stride, cr, hc_H, P,
                                                              pair_, S);
}

/* row i of G for every column j in (i, len_H]: one thread per row slot, all planes */
__global__ void
ly_carry_kernel(const int nfiles, const int i, const int length,
                const cuda_param_t* __restrict__ P, const char* __restrict__ pair_,
                const unsigned int* __restrict__ S, const unsigned int* __restrict__ hccc,
                const int* __restrict__ c_tri, const int* __restrict__ c_ring,
                const size_t c_ring_stride,
                const size_t* __restrict__ tri_off_H, const size_t* __restrict__ row_off_H,
                const size_t* __restrict__ hc_off_H, const size_t row_total,
                const int* __restrict__ Gp, int* __restrict__ Gc, int* Er)
{
  const size_t m = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (m >= row_total) return;
  const int    H = flatten_index_to_H(m, row_off_H, nfiles);
  const size_t o = row_off_H[H];
  const int    j = (int)(m - o);
  const int  len = (int)(row_off_H[H + 1] - o) - 1;
  /* slots j <= i and past the record have no reader */
  if (j <= i || j > len) return;

  const c_ring_reader cr = ly_reader(c_ring, c_ring_stride, o);

  const unsigned int*  hc_H = &hccc[hc_off_H[H]];
  const int s_stride = S_STRIDE(length);
  const int carry_ok = j - 1 > i + 1;

#pragma unroll 1
  for (int u = LY_U0; u <= MAXLOOP; u++)
    Gc[(size_t)(u - LY_U0) * row_total + m] =
      ly_carry_u(u, i, j, H, o, s_stride, carry_ok, cr, hc_H, P, pair_, S, row_total, Gp, Er);
  ly_entry_store(Er, i, j, H, o, s_stride, cr, hc_H, P, pair_, S, row_total);
}

/*
 *  The same row on a 3-D grid: z is the record, x is j - (i + 1), y a group of PT planes
 *  starting at LY_U0 + y * PT. The group y = 0 also stores the e row.
 */
template<int PT>
__global__ void
ly_carry3_kernel(const int i, const int length,
                 const cuda_param_t* __restrict__ P, const char* __restrict__ pair_,
                 const unsigned int* __restrict__ S, const unsigned int* __restrict__ hccc,
                 const int* __restrict__ c_tri, const int* __restrict__ c_ring,
                 const size_t c_ring_stride,
                 const size_t* __restrict__ tri_off_H, const size_t* __restrict__ row_off_H,
                 const size_t* __restrict__ hc_off_H, const size_t row_total,
                 const int* __restrict__ Gp, int* __restrict__ Gc, int* Er)
{
  const int    H   = (int)blockIdx.z;
  const size_t o   = row_off_H[H];
  const int    len = (int)(row_off_H[H + 1] - o) - 1;
  const int    j   = i + 1 + (int)(blockIdx.x * blockDim.x + threadIdx.x);
  if (j > len) return;
  const size_t m = o + (size_t)j;

  const c_ring_reader cr = ly_reader(c_ring, c_ring_stride, o);
  const unsigned int*  hc_H = &hccc[hc_off_H[H]];
  const int s_stride = S_STRIDE(length);
  const int carry_ok = j - 1 > i + 1;

  const int u0 = LY_U0 + (int)blockIdx.y * PT;
#pragma unroll 1
  for (int t = 0; t < PT; t++) {
    const int u = u0 + t;
    Gc[(size_t)(u - LY_U0) * row_total + m] =
      ly_carry_u(u, i, j, H, o, s_stride, carry_ok, cr, hc_H, P, pair_, S, row_total, Gp, Er);
  }
  if (blockIdx.y == 0) ly_entry_store(Er, i, j, H, o, s_stride, cr, hc_H, P, pair_, S, row_total);
}

/* launch one row of G on the cell stream */
static void
ly_carry_row(const int nfiles, const int i, const int length)
{
  int* Gc = d_ly_G[i & 1];
  const int* Gp = d_ly_G[(i + 1) & 1];
  int* Er = d_ly_E;
  const size_t rt = g_row_total;
  const int nbr = (int)((rt + 127) / 128);
  if (nfiles <= 65535 && nfiles == g_ly_n) {
    long act = 0;
    for (int H = 0; H < g_ly_n; H++) if (g_ly_len[H] > i) act += g_ly_len[H] - i;
    if (act == 0) return;                      /* no record reaches past i */
    const long cap = ly_capacity();
    /* 5 planes per thread, or 1 where 5 would not fill the device */
    const int pt = (act * 5 >= cap) ? 5 : 1;
    const int  w   = g_ly_lmax - i;                              /* columns of the widest record */
    const int  bx  = w >= 128 ? 128 : ((w + 31) / 32) * 32;     /* smaller blocks for narrow rows */
    const dim3 grid((unsigned)((w + bx - 1) / bx), (unsigned)(LY_NU / pt), (unsigned)nfiles);
#define LY_CARRY3K(...) \
    __VA_ARGS__<<<grid, bx, 0, vrna_cuda_stream_cell()>>>(i, length, d_param, d_pair, \
        d_S, d_hccc, d_c, d_c_ring, g_row_total, d_tri_off_H, d_row_off_H, d_hc_off_H, rt, Gp, \
        Gc, Er)
#define LY_CARRY3(PT_) LY_CARRY3K(ly_carry3_kernel<PT_>)
    if (pt == 5) LY_CARRY3(5); else LY_CARRY3(1);
#undef LY_CARRY3
#undef LY_CARRY3K
  } else {
    ly_carry_kernel<<<nbr, 128, 0, vrna_cuda_stream_cell()>>>(nfiles, i, length, d_param, d_pair,
        d_S, d_hccc, d_c, d_c_ring, g_row_total, d_tri_off_H, d_row_off_H, d_hc_off_H, rt, Gp, Gc,
        Er);
  }
  gpuErrchk( cudaPeekAtLastError() );
}

/* runs before the cell kernel of the row, on the same stream, so the cells read this row of G */
static void
ly_eval_row(const int nfiles, const int i, const int length)
{
  ly_carry_row(nfiles, i, length);
}
