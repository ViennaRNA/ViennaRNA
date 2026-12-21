/*
 *  CUDA MFE backend: device discovery, the streams of the row schedule,
 *  the per-row offset tables and the device-to-host transfer streams
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#else
/* without config.h the fold compound has another layout here than in the host objects */
#error "a .cu file must be compiled with -DHAVE_CONFIG_H (see NVCC_ALL_FLAGS)"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cuda_runtime.h>

extern "C" {
#include "ViennaRNA/utils/log.h"
}
#include "ViennaRNA/model.h"
#include "ViennaRNA/params/basic.h"
#include "ViennaRNA/fold_compound.h"

/* non-zero when routine diagnostics are suppressed; errors still print */


extern "C" unsigned int
vrna_cuda_device_count(void)
{
  int         n;
  cudaError_t err;

  n   = 0;
  err = cudaGetDeviceCount(&n);

  /* no device, no driver or a mismatch of the two: decline without a message */
  if (err != cudaSuccess) {
    cudaGetLastError();     /* clear the sticky error */
    return 0u;
  }

  return (n > 0) ? (unsigned int)n : 0u;
}

/*
 * size of vrna_fold_compound_t (0), vrna_md_t (1) or vrna_param_t (2) as device code
 * sees it; the host refuses the backend when its own sizes differ
 */
extern "C" size_t
vrna_cuda_struct_size_dev(int which)
{
  switch (which) {
    case 0:
      return sizeof(vrna_fold_compound_t);
    case 1:
      return sizeof(vrna_md_t);
    case 2:
      return sizeof(vrna_param_t);
  }

  return 0;
}

/*
 * Streams of the row schedule. Row i issues int_loop(i), which reads c of rows > i,
 * hp_mb_3p(i), which reads only the sequence, the parameters and the hard constraint
 * masks, and new_c(i), which joins both with DMLi1 of row i + 1. hp_mb_3p(i) runs
 * beside int_loop(i) on a stream of its own, and the multibranch chain of row i runs
 * beside the cell work of row i - 1. When a stream cannot be created, each accessor
 * returns the next stream down, which only serialises the schedule.
 */

/* 0, the default stream, unless vrna_cuda_streams_init() created them */
static cudaStream_t g_stream_cell = 0;   /* int_loop, new_c, vrna_cuda_load_c, fml_* */
static cudaStream_t g_stream_hp   = 0;   /* hp_mb_3p */
static cudaStream_t g_stream_md   = 0;   /* fml_scan, the md graph, fml_prev, snapshot */
static cudaEvent_t  g_ev_md       = NULL;   /* snapshot(i) finished: DMLi1 is that of row i */

/*
 * one event per row parity: the host may queue hp_mb_3p several rows ahead, and with
 * two parity buffers hp_mb_3p(i) would overwrite the buffer fml_scan(i + 2) still
 * reads. hp_mb_3p(i) therefore waits for the fml_scan that last read its buffer.
 */
static cudaEvent_t  g_ev_scan[2]  = { NULL, NULL };
static cudaEvent_t  g_ev_hp       = NULL;   /* hp_mb_3p(i) finished */
static cudaEvent_t  g_ev_cell     = NULL;   /* the cell chain reached a join */

/* end the program unless an event could be created */
static void
streams_event(cudaEvent_t *ev)
{
  const cudaError_t rc = cudaEventCreateWithFlags(ev, cudaEventDisableTiming);

  if (rc != cudaSuccess) {
    vrna_log_error("CUDA event creation failed: %s", cudaGetErrorString(rc));
    exit(EXIT_FAILURE);
  }
}

extern "C" void
vrna_cuda_streams_init(void)
{
  if (g_stream_cell == 0) {
    /* non-blocking: a blocking stream would synchronise with the default stream */
    if (cudaStreamCreateWithFlags(&g_stream_cell, cudaStreamNonBlocking) != cudaSuccess) {
      vrna_log_warning("CUDA stream creation failed, kernels run on one stream");
      g_stream_cell = 0;
      return;
    }
    if (cudaStreamCreateWithFlags(&g_stream_hp, cudaStreamNonBlocking) != cudaSuccess) {
      vrna_log_warning("CUDA stream creation failed, kernels run on one stream");
      cudaStreamDestroy(g_stream_cell);
      g_stream_cell = 0; g_stream_hp = 0;
      return;
    }
    /* the events only order streams; timing would cost a synchronisation */
    streams_event(&g_ev_hp);
    streams_event(&g_ev_cell);
    /* hp_mb_3p(i) must not overwrite a parity buffer an earlier fml_scan still reads */
    streams_event(&g_ev_scan[0]);
    streams_event(&g_ev_scan[1]);

    /* a stream for the multibranch chain; without it the chain stays on the cell stream */
    if (cudaStreamCreateWithFlags(&g_stream_md, cudaStreamNonBlocking) != cudaSuccess) {
      vrna_log_warning("CUDA stream creation failed, kernels run on one stream");
      g_stream_md = 0;
    } else {
      streams_event(&g_ev_md);
    }
  }
}


extern "C" void
vrna_cuda_streams_teardown(void)
{
  if (g_stream_cell) { cudaStreamDestroy(g_stream_cell); g_stream_cell = 0; }
  if (g_stream_hp)   { cudaStreamDestroy(g_stream_hp);   g_stream_hp   = 0; }
  if (g_stream_md)   { cudaStreamDestroy(g_stream_md);   g_stream_md   = 0; }
  if (g_ev_md)       { cudaEventDestroy(g_ev_md);        g_ev_md       = NULL; }
  if (g_ev_scan[0])  { cudaEventDestroy(g_ev_scan[0]);   g_ev_scan[0]  = NULL; }
  if (g_ev_scan[1])  { cudaEventDestroy(g_ev_scan[1]);   g_ev_scan[1]  = NULL; }
  if (g_ev_hp)       { cudaEventDestroy(g_ev_hp);        g_ev_hp       = NULL; }
  if (g_ev_cell)     { cudaEventDestroy(g_ev_cell);      g_ev_cell     = NULL; }
}


extern "C" cudaStream_t vrna_cuda_stream_cell(void) { return g_stream_cell; }
extern "C" cudaStream_t vrna_cuda_stream_hp(void)
{
  return g_stream_hp ? g_stream_hp : g_stream_cell;
}
extern "C" cudaStream_t vrna_cuda_stream_md(void)
{
  return g_stream_md ? g_stream_md : g_stream_cell;
}

/*
 * The two edges of the md stream: fml_scan(i) must not read c of row i before
 * vrna_cuda_load_c(i) has written it on the cell stream, and new_c(i - 1) must not
 * read DMLi1 before snapshot(i) has published it. The four functions do nothing
 * without the md stream, where program order on the shared stream gives the same.
 */
extern "C" void
vrna_cuda_stream_cell_done(void)
{
  if (g_ev_cell && g_stream_md)
    (void)cudaEventRecord(g_ev_cell, g_stream_cell);
}

extern "C" void
vrna_cuda_stream_md_wait_cell(void)
{
  if (g_ev_cell && g_stream_md)
    (void)cudaStreamWaitEvent(g_stream_md, g_ev_cell, 0);
}

extern "C" void
vrna_cuda_stream_md_done(void)
{
  if (g_ev_md && g_stream_md)
    (void)cudaEventRecord(g_ev_md, g_stream_md);
}

/* fml_scan(i) has read the parity buffer of row i */
extern "C" void
vrna_cuda_stream_scan_done(int i)
{
  if (g_ev_scan[0])
    (void)cudaEventRecord(g_ev_scan[i & 1], vrna_cuda_stream_md());
}

/*
 * hp_mb_3p(i) waits for the fml_scan of row i + 2, the last reader of its buffer, or
 * without the md stream for that of row i + 1; an unrecorded event does not wait
 */
extern "C" void
vrna_cuda_stream_wait_scan(int i)
{
  if (g_ev_scan[0] && g_stream_hp)
    (void)cudaStreamWaitEvent(g_stream_hp,
                              g_ev_scan[(g_stream_md ? i : i + 1) & 1], 0);
}

extern "C" void
vrna_cuda_stream_wait_md(void)
{
  if (g_ev_md && g_stream_md)
    (void)cudaStreamWaitEvent(g_stream_cell, g_ev_md, 0);
}

/* record that hp_mb_3p(i) has finished; does nothing without the hp stream */
extern "C" void
vrna_cuda_stream_hp_done(void)
{
  if (g_ev_hp && g_stream_hp)
    (void)cudaEventRecord(g_ev_hp, g_stream_hp);
}

/* the cell chain waits here for hp_mb_3p(i) */
extern "C" void
vrna_cuda_stream_wait_hp(void)
{
  if (g_ev_hp && g_stream_hp)
    (void)cudaStreamWaitEvent(g_stream_cell, g_ev_hp, 0);
}

/* wait for everything issued so far on all streams */
extern "C" void
vrna_cuda_streams_sync(void)
{
  cudaError_t rc = cudaSuccess;

  if (g_stream_cell) rc = cudaStreamSynchronize(g_stream_cell);
  if ((rc == cudaSuccess) && g_stream_hp) rc = cudaStreamSynchronize(g_stream_hp);
  if ((rc == cudaSuccess) && g_stream_md) rc = cudaStreamSynchronize(g_stream_md);

  if (rc != cudaSuccess) {
    vrna_log_error("stream sync failed: %s",
                   cudaGetErrorString(rc));
    cudaGetLastError();
  }
}

/*
 * The device memory of a chunk is one block. vrna_cuda_arena_count() starts a pass in
 * which vrna_cuda_arena_alloc() adds up the requests of the chunk and hands out NULL;
 * vrna_cuda_arena_commit() allocates their sum at once, and the same requests, made
 * again in the same order, then receive consecutive parts of the block.
 */
#define ARENA_ALIGN ((size_t)256)

static char   *g_arena          = NULL;
static size_t g_arena_size      = 0;
static size_t g_arena_used      = 0;
static int    g_arena_counting  = 0;

extern "C" void
vrna_cuda_arena_free(void)
{
  if (g_arena) {
    cudaError_t rc = cudaFree(g_arena);

    if (rc != cudaSuccess) {
      vrna_log_error("device memory: free failed: %s", cudaGetErrorString(rc));
      exit(EXIT_FAILURE);
    }
  }

  g_arena           = NULL;
  g_arena_size      = g_arena_used = 0;
  g_arena_counting  = 0;
}

extern "C" void
vrna_cuda_arena_count(void)
{
  vrna_cuda_arena_free();
  g_arena_counting = 1;
}

extern "C" int
vrna_cuda_arena_counting(void)
{
  return g_arena_counting;
}

/* allocate what was counted; returns 0 if the device does not have it */
extern "C" int
vrna_cuda_arena_commit(void)
{
  const size_t  size = g_arena_used ? g_arena_used : ARENA_ALIGN;
  void          *p   = NULL;

  g_arena_counting  = 0;
  g_arena_used      = 0;

  if (cudaMalloc(&p, size) != cudaSuccess) {
    cudaGetLastError();   /* clear the error, the caller declines the chunk */
    return 0;
  }

  g_arena       = (char *)p;
  g_arena_size  = size;
  return 1;
}

/* the bytes a request of the given size takes from the block */
extern "C" size_t
vrna_cuda_arena_bytes(size_t bytes)
{
  return (bytes ? (bytes + ARENA_ALIGN - 1) / ARENA_ALIGN : 1) * ARENA_ALIGN;
}

extern "C" void
vrna_cuda_arena_alloc(void **pp, size_t bytes)
{
  const size_t n = vrna_cuda_arena_bytes(bytes);

  if (g_arena_counting) {
    *pp           = NULL;
    g_arena_used += n;
    return;
  }

  if ((!g_arena) || (g_arena_used + n > g_arena_size)) {
    vrna_log_error("device memory: a request of %zu bytes was not counted", bytes);
    exit(EXIT_FAILURE);
  }

  *pp           = g_arena + g_arena_used;
  g_arena_used += n;
}

/*
 * Row tables. In a lock-step sweep the tables size_off_H and side_off_H of every
 * row depend on the record lengths only. Each row i has a slot of its own, filled on
 * the host and uploaded once before the first row, so a kernel queued on any stream
 * never sees a slot change. The host copy is the one fill_arrays_loop.c reads.
 */

/* page-locked allocation with a fallback to malloc(); this file does not include cuda_internal.h */
static void *
rt_pinned_alloc(const size_t bytes, int *pinned)
{
  void *p = NULL;

  if (cudaHostAlloc(&p, bytes, cudaHostAllocDefault) == cudaSuccess) {
    *pinned = 1;
    return p;
  }

  cudaGetLastError();
  *pinned = 0;
  return malloc(bytes);
}

static void
rt_pinned_free(void *p, const int pinned)
{
  if (!p) return;
  if (pinned) cudaFreeHost(p);
  else        free(p);
}

static void
rt_check(const cudaError_t rc, const char *what)
{
  if (rc != cudaSuccess) {
    vrna_log_error("row tables: %s failed: %s",
                   what,
                   cudaGetErrorString(rc));
    exit(EXIT_FAILURE);
  }
}

/*
 * a row slot holds nfiles + 1 cumulative offsets and then its column shift, which a
 * kernel adds when it turns a flat index into a column (0 for a whole row)
 */
#define RT_STRIDE(n) ((size_t)(n) + 1)

static size_t *g_rt_size_h = NULL, *g_rt_side_h = NULL;   /* host */
static int     g_rt_size_pin = 0, g_rt_side_pin = 0;
static size_t *g_rt_size_d = NULL, *g_rt_side_d = NULL;   /* device */
static int     g_rt_nfiles = 0, g_rt_iters = -1;

extern "C" void
vrna_cuda_rowtab_end(void)
{
  /* queued kernels on any stream may still hold slot pointers */
  if (g_rt_size_d)
    rt_check(cudaDeviceSynchronize(), "drain before free");
  rt_pinned_free(g_rt_size_h, g_rt_size_pin);
  rt_pinned_free(g_rt_side_h, g_rt_side_pin);
  g_rt_size_h = g_rt_side_h = NULL;
  g_rt_size_d = g_rt_side_d = NULL;   /* parts of the block of the chunk */
  g_rt_nfiles = 0;
  g_rt_iters  = -1;
}

/* the device tables for rows 0..iters, from the block of the chunk */
extern "C" void
vrna_cuda_rowtab_reserve(const int nfiles, const int iters)
{
  const size_t rows = (size_t)((iters > 0 ? iters : 0) + 1);
  const size_t ob   = rows * RT_STRIDE(nfiles) * sizeof(size_t);

  vrna_cuda_arena_alloc((void **)&g_rt_size_d, ob);
  vrna_cuda_arena_alloc((void **)&g_rt_side_d, ob);
}

/* allocate the host slots for rows 0..iters; row 0 is unused, so that i indexes directly */
extern "C" void
vrna_cuda_rowtab_begin(const int nfiles, const int iters)
{
  const size_t rows = (size_t)((iters > 0 ? iters : 0) + 1);
  const size_t ob   = rows * RT_STRIDE(nfiles) * sizeof(size_t);

  rt_pinned_free(g_rt_size_h, g_rt_size_pin);
  rt_pinned_free(g_rt_side_h, g_rt_side_pin);

  g_rt_size_h = (size_t *)rt_pinned_alloc(ob, &g_rt_size_pin);
  g_rt_side_h = (size_t *)rt_pinned_alloc(ob, &g_rt_side_pin);
  if ((!g_rt_size_h) || (!g_rt_side_h)) {
    vrna_log_error("row tables: host allocation of %zu bytes failed",
                   2 * ob);
    exit(EXIT_FAILURE);
  }
  memset(g_rt_size_h, 0, ob);
  memset(g_rt_side_h, 0, ob);

  if ((!g_rt_size_d) || (!g_rt_side_d)) {
    vrna_log_error("row tables: no device memory was reserved");
    exit(EXIT_FAILURE);
  }

  g_rt_nfiles = nfiles;
  g_rt_iters  = (int)rows - 1;
}

static void
rowtab_check(const int i)
{
  if ((i < 0) || (i > g_rt_iters) || (!g_rt_size_h)) {
    vrna_log_error("row tables: row %d outside 0..%d",
                   i,
                   g_rt_iters);
    exit(EXIT_FAILURE);
  }
}

extern "C" size_t *vrna_cuda_rowtab_size_host(const int i)
{
  rowtab_check(i);
  return g_rt_size_h + (size_t)i * RT_STRIDE(g_rt_nfiles);
}
extern "C" size_t *vrna_cuda_rowtab_side_host(const int i)
{
  rowtab_check(i);
  return g_rt_side_h + (size_t)i * RT_STRIDE(g_rt_nfiles);
}

extern "C" const size_t *vrna_cuda_rowtab_size(const int i)
{
  rowtab_check(i);
  return g_rt_size_d + (size_t)i * RT_STRIDE(g_rt_nfiles);
}
extern "C" const size_t *vrna_cuda_rowtab_side(const int i)
{
  rowtab_check(i);
  return g_rt_side_d + (size_t)i * RT_STRIDE(g_rt_nfiles);
}

static void
rowtab_copy(const size_t lo_o, const size_t n_o)
{
  rt_check(cudaMemcpy(g_rt_size_d + lo_o, g_rt_size_h + lo_o, n_o * sizeof(size_t),
                      cudaMemcpyHostToDevice), "upload");
  rt_check(cudaMemcpy(g_rt_side_d + lo_o, g_rt_side_h + lo_o, n_o * sizeof(size_t),
                      cudaMemcpyHostToDevice), "upload");
}

/*
 * Upload all slots before the sweep. A copy from pageable memory may return before
 * it has completed and the non-blocking row streams are not ordered behind it, so
 * the default stream is synchronised; this also orders the other setup uploads.
 */
extern "C" void
vrna_cuda_rowtab_upload_all(void)
{
  const size_t rows = (size_t)(g_rt_iters + 1);

  rowtab_check(0);
  rowtab_copy(0, rows * RT_STRIDE(g_rt_nfiles));
  rt_check(cudaStreamSynchronize(0), "upload: setup drain");
}

/*
 * Transfer streams. Each backtrack worker fetches its matrices on a stream of its
 * own, in slices through a pinned staging buffer of fixed size, and copies each slice
 * into ordinary memory. Streams and buffers are created on demand and kept for the
 * life of the process, so a worker index always maps to the same stream.
 */
#define RT_XFER_MAX 256
static cudaStream_t g_xfer[RT_XFER_MAX];
static void        *g_xfer_stage[RT_XFER_MAX];
static int          g_xfer_stage_pin[RT_XFER_MAX];
static int          g_xfer_n = 0;

/* size of the pinned staging buffer of a worker */
#define RT_STAGE_BYTES ((size_t)8 << 20)

/* make streams for n workers; not thread-safe, call before the workers start */
extern "C" void
vrna_cuda_xfer_begin(const int n)
{
  const int want = (n < 1) ? 1 : ((n > RT_XFER_MAX) ? RT_XFER_MAX : n);

  while (g_xfer_n < want) {
    rt_check(cudaStreamCreate(&g_xfer[g_xfer_n]), "copy stream create");
    g_xfer_stage[g_xfer_n] = rt_pinned_alloc(RT_STAGE_BYTES, &g_xfer_stage_pin[g_xfer_n]);
    if (!g_xfer_stage[g_xfer_n]) {
      vrna_log_error("copy stage allocation failed");
      exit(EXIT_FAILURE);
    }
    g_xfer_n++;
  }
}

/* device-to-host copy for worker w */
extern "C++" void
vrna_cuda_d2h_w(void *dst, const void *src, const size_t bytes, const int w)
{
  if (g_xfer_n == 0)
    vrna_cuda_xfer_begin(1);

  {
    const int          k     = w % g_xfer_n;
    const cudaStream_t s     = g_xfer[k];
    const size_t       slice = RT_STAGE_BYTES;
    size_t             off;

    for (off = 0; off < bytes; off += slice) {
      const size_t n = (bytes - off < slice) ? (bytes - off) : slice;

      rt_check(cudaMemcpyAsync(g_xfer_stage[k], (const char *)src + off, n,
                               cudaMemcpyDeviceToHost, s), "fetch slice");
      rt_check(cudaStreamSynchronize(s), "fetch slice sync");
      memcpy((char *)dst + off, g_xfer_stage[k], n);
    }
  }
}
