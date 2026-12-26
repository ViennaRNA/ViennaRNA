/*
 *  GPU batch path of RNAfold, included by RNAfold.c
 *
 *  Collects input records into chunks, folds each chunk with vrna_mfe_cuda()
 *  and hands the records back to process_record() with their results attached.
 */

#include <stdint.h>
#include <pthread.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif

#include "ViennaRNA/sequences/utils.h"

#include "../cuda/mfe_cuda.h"
#include "../cuda/cuda_internal.h"

/* what gpu_batch_offer() returns */
#define GPU_BATCH_NOT_TAKEN 0
#define GPU_BATCH_TAKEN     1
#define GPU_BATCH_TOO_BIG   2

/*
 * Decide once per run whether the options allow the GPU batch path. A run that
 * does not qualify is folded on the per-record CPU path; why receives the reason.
 * Partition function, MEA and plots are unaffected: process_record() computes
 * them itself, the batch path supplies only the MFE energy and structure.
 */
static int
gpu_path_usable(struct options *opt,
                const char    **why)
{
  vrna_md_t *md = &(opt->md);

#define NO(msg) do { if (why) *why = (msg); return 0; } while (0)

  if (md->gquad)
    NO("G-quadruplexes are not accelerated");

  if (md->circ)
    NO("circular RNA is not accelerated");

  /*
   * model details the sweep does not implement, in step with vrna_cuda_engine_supports();
   * dangle models 1 and 3 need a second multibranch row, model 3 also coaxial stacking
   */
  if ((md->dangles != 0) && (md->dangles != 2))
    NO("dangle model 1 or 3 (0 and 2 are accelerated)");
  if (md->energy_set != 0)      NO("non-default energy set");
  if (md->noLP)
    NO("--noLP is not accelerated");
  if (md->salt != VRNA_MODEL_DEFAULT_SALT)
    NO("--salt is not accelerated");
  /* constraints and per-record data the device does not read */
  if ((fold_constrained) || (opt->constraint_file) || (opt->cmds))
    NO("constraints are not accelerated");

  if (opt->probing_data)        NO("probing/SHAPE data");
  if (opt->mod_params)          NO("modified bases");
  if (opt->ligandMotif)         NO("a ligand motif");

#undef NO

  if (why)
    *why = NULL;

  return 1;
}


/*
 * Whether process_record() builds a fold compound for an already folded record.
 * The build pipeline is used only when it does not, since those compounds would
 * be built on the thread pool while the builder thread runs. Anything not listed
 * counts as needing one.
 */
static int
output_needs_compound(struct options *opt)
{
  return !(opt->noPS && !opt->pf && !opt->MEA && !opt->lucky &&
           !opt->verbose && !opt->benchmark &&
           !fold_constrained && !opt->constraint_file &&
           !opt->probing_data && !opt->ligandMotif &&
           !opt->cmds && !opt->mod_params);
}


/* a chunk between build and fold; built tells whether it owns fold compounds */
struct gpu_batch {
  struct record_data    **chunk;
  int                     n;
  vrna_fold_compound_t  **VC;
  char                  **Str;
  float                  *EN;
  int                     built;
};


/*
 * threads that build the fold compounds of a chunk, sized from the online cores; sizing
 * them jointly from -j, the cores and the devices is the next step
 */
static int
gpu_build_threads(void)
{
  static int v = -1;

  if (v < 0) {
    long hw = sysconf(_SC_NPROCESSORS_ONLN);

    v = (hw > 1) ? (int)hw : 1;
  }

  return v;
}


struct build_range {
  struct gpu_batch  *b;
  struct options    *opt;
  int                lo, hi;      /* [lo, hi) */
};


static void build_one(struct gpu_batch *b, struct options *opt, int i);


static void *
build_range_main(void *p)
{
  struct build_range *r = (struct build_range *)p;
  int                 i;

  for (i = r->lo; i < r->hi; i++)
    build_one(r->b, r->opt, i);

  return NULL;
}


/* build every fold compound of the batch; host only, touches no device state */
static void
build_gpu_batch(struct gpu_batch *b,
                struct options   *opt)
{
  int                   n     = b->n;
  int                   i;

  b->VC  = (vrna_fold_compound_t **)vrna_alloc(sizeof(void *) * n);
  b->Str = (char **)vrna_alloc(sizeof(char *) * n);
  b->EN  = (float *)vrna_alloc(sizeof(float) * n);

  const int    nthr    = gpu_build_threads();

  const int    ngot  = ((nthr <= 1) || (n < 2)) ? 1 : ((nthr < n) ? nthr : n);

  if (ngot <= 1) {
    for (i = 0; i < n; i++)
      build_one(b, opt, i);
  } else {
    /* records are independent: each thread writes only VC[i] and Str[i] of its range */
    const int  t = ngot;
    pthread_t  *th = (pthread_t *)vrna_alloc(sizeof(pthread_t) * t);
    struct build_range *rg =
      (struct build_range *)vrna_alloc(sizeof(struct build_range) * t);
    int        k, started = 0;

    for (k = 0; k < t; k++) {
      rg[k].b   = b;
      rg[k].opt = opt;
      rg[k].lo  = (int)((long)n * k / t);
      rg[k].hi  = (int)((long)n * (k + 1) / t);

      if (pthread_create(&th[k], NULL, build_range_main, &rg[k]) == 0)
        started++;
      else
        break;              /* this range is built inline below */
    }

    for (k = started; k < t; k++)
      build_range_main(&rg[k]);

    for (k = 0; k < started; k++)
      pthread_join(th[k], NULL);

    free(th);
    free(rg);
  }

  b->built       = 1;
}


static void
build_one(struct gpu_batch *b,
          struct options   *opt,
          int               i)
{
  struct record_data **chunk = b->chunk;

  /* the sequence as process_record() folds it: T to U unless --noconv, upper case */
  char *seq = strdup(chunk[i]->sequence);

  if (!opt->noconv)
    vrna_seq_toRNA(seq);

  vrna_seq_toupper(seq);
  b->VC[i] = vrna_fold_compound(seq, &(opt->md), VRNA_OPTION_DEFAULT);
  free(seq);


  b->Str[i] = (char *)vrna_alloc(sizeof(char) * (strlen(chunk[i]->sequence) + 1));
}


/* attach the results to the records, free the compounds and dispatch the output */
static void
finish_gpu_batch(struct gpu_batch *b)
{
  struct record_data    **chunk = b->chunk;
  int                     n     = b->n;
  vrna_fold_compound_t  **VC    = b->VC;
  char                  **Str   = b->Str;
  float                  *EN    = b->EN;
  int                     i;

  for (i = 0; i < n; i++) {
    chunk[i]->prefolded           = 1;
    chunk[i]->prefolded_energy    = EN[i];
    chunk[i]->prefolded_structure = Str[i];   /* handed over; freed with the record */
    vrna_fold_compound_free(VC[i]);
  }
#ifdef __GLIBC__
  /* return the freed tables to the system; glibc keeps them in the arena otherwise */
  malloc_trim(0);
#endif

  for (i = 0; i < n; i++)
    RUN_IN_PARALLEL(process_record, chunk[i]);

  free(VC);
  free(Str);
  free(EN);
  b->VC = NULL; b->Str = NULL; b->EN = NULL; b->built = 0;
}


/*
 * Records of a chunk the device declined. Each waits for whoever takes it first: a job
 * of the -j pool, which processes it like any record of the CPU path, or the next chunk
 * for the device. Without a pool the next chunk is the only taker; a record that is
 * declined again, or still waits when the input ends, is processed on this thread.
 */
struct pending {
  struct record_data  *record;
  int                 claimed;
  int                 refs;   /* the list, and the job if there is a pool */
};

static pthread_mutex_t  pending_mutex = PTHREAD_MUTEX_INITIALIZER;
static struct pending   **pending_list;   /* used by the main thread only */
static int              pending_n;
static int              pending_cap;


/* give up a reference to e; returns whether the caller is the first to claim the record */
static int
pending_claim(struct pending *e)
{
  int first;

  pthread_mutex_lock(&pending_mutex);
  first       = !e->claimed;
  e->claimed  = 1;
  if (--e->refs == 0)
    free(e);

  pthread_mutex_unlock(&pending_mutex);

  return first;
}


/* the job of the -j pool for a pending record */
static void
gpu_pending_job(void *entry)
{
  struct pending      *e      = (struct pending *)entry;
  struct record_data  *record = e->record;

  if (pending_claim(e))
    process_record(record);
}


static int offer_into_chunk(struct record_data *record, struct options *opt);
static int gpu_interactive;


/*
 * take the pending records no job has claimed: into the chunk being collected, or,
 * at the end of the input, to the per-record path
 */
static void
pending_take(struct options *opt,
             int            at_end)
{
  struct pending  **list = pending_list;
  int             n      = pending_n;
  int             i;

  /* a chunk declined during the loop below starts a new list */
  pending_list  = NULL;
  pending_n     = pending_cap = 0;

  for (i = 0; i < n; i++) {
    struct record_data *record = list[i]->record;

    if (!pending_claim(list[i]))
      continue;

    if ((at_end) || (offer_into_chunk(record, opt) == GPU_BATCH_TOO_BIG))
      RUN_IN_PARALLEL(process_record, record);
  }

  free(list);
}


/* release a batch the device declined and leave its records pending */
static void
decline_gpu_batch(struct gpu_batch *b)
{
  int       i;
  const int pool =
#if VRNA_WITH_PTHREADS
    (max_threads > 1);
#else
    0;
#endif

  for (i = 0; i < b->n; i++) {
    vrna_fold_compound_free(b->VC[i]);
    free(b->Str[i]);
  }

  free(b->VC);
  free(b->Str);
  free(b->EN);
  b->VC = NULL; b->Str = NULL; b->EN = NULL; b->built = 0;

  for (i = 0; i < b->n; i++) {
    struct record_data  *record = b->chunk[i];
    struct pending      *e;

    /* nobody else can take it: a terminal waits, or the only taker declined twice */
    if ((gpu_interactive) || ((!pool) && (record->cuda_declined))) {
      RUN_IN_PARALLEL(process_record, record);
      continue;
    }

    record->cuda_declined = 1;

    e           = (struct pending *)vrna_alloc(sizeof(*e));
    e->record   = record;
    e->claimed  = 0;
    e->refs     = pool ? 2 : 1;

    if (pending_n == pending_cap) {
      pending_cap   = pending_cap ? pending_cap * 2 : 64;
      pending_list  = (struct pending **)vrna_realloc(pending_list,
                                                      sizeof(void *) * pending_cap);
    }

    pending_list[pending_n++] = e;

    if (pool)
      RUN_IN_PARALLEL(gpu_pending_job, e);
  }
}


/* fold a built batch, release the device and finish it; all device work is on this thread */
static void
fold_gpu_batch(struct gpu_batch *b,
               struct options   *opt)
{
  int                     n     = b->n;
  vrna_fold_compound_t  **VC    = b->VC;
  char                  **Str   = b->Str;
  float                  *EN    = b->EN;

  (void)opt;

  const int done = vrna_mfe_cuda(VC, (size_t)n, Str, EN);

  /* release the device state this chunk sized before the next chunk sizes its own */
  vrna_cuda_md_teardown();
  vrna_cuda_int_loop_teardown();
  vrna_cuda_hp_mb_teardown();

  if (done)
    finish_gpu_batch(b);
  else
    decline_gpu_batch(b);
}


/*
 * Build pipeline, one chunk deep: while the device folds chunk N, one host thread
 * builds the fold compounds of chunk N+1. Used when both chunks fit the host memory
 * that is free, see fits_build_pipeline().
 */

struct builder_arg {
  struct gpu_batch  *b;
  struct options    *opt;
};


static void *
builder_main(void *p)
{
  struct builder_arg *a = (struct builder_arg *)p;

  build_gpu_batch(a->b, a->opt);
  return NULL;
}


/* build and fold one chunk serially */
static void
flush_gpu_chunk(struct record_data **chunk,
                int                  n,
                struct options      *opt)
{
  struct gpu_batch b;

  if (n <= 0)
    return;

  memset(&b, 0, sizeof(b));
  b.chunk = chunk;
  b.n     = n;

  build_gpu_batch(&b, opt);
  fold_gpu_batch(&b, opt);
}


/* the built chunk waiting to be folded */
static struct gpu_batch *g_pending = NULL;


static void
pipeline_drain(struct options *opt)
{
  if (g_pending) {
    struct gpu_batch *b = g_pending;

    g_pending = NULL;          /* clear first: fold_gpu_batch() dispatches output */
    fold_gpu_batch(b, opt);
    free(b->chunk);
    free(b);
  }
}


/* estimated host bytes of a chunk's fold compounds, and its longest record */
static size_t
chunk_host_of(struct record_data  **chunk,
              int                 n,
              size_t              *lmax)
{
  size_t  b = 0, m = 0;
  int     i;

  for (i = 0; i < n; i++) {
    const size_t l = chunk[i]->sequence ? strlen(chunk[i]->sequence) : 0;

    b += vrna_budget_compound_bytes(l);
    if (l > m)
      m = l;
  }

  if (lmax)
    *lmax = m;

  return b;
}


/*
 * whether the build pipeline fits the free host memory: the next chunk is built while
 * the pending one folds and backtracks, so both sets of compounds are resident
 */
static int
fits_build_pipeline(struct record_data  **chunk,
                           int                 n,
                           struct options      *opt)
{
  const size_t  ram = vrna_budget_ram_limit();
  size_t        l1 = 0, l2 = 0, need;
  int           fits;

  if (ram == SIZE_MAX)
    return 1;

  need = vrna_budget_rss() + chunk_host_of(chunk, n, &l1);
  if (g_pending)
    (void)chunk_host_of(g_pending->chunk, g_pending->n, &l2);

  need += vrna_budget_worker_bytes((l1 > l2) ? l1 : l2);
  fits  = (need <= ram);

  return fits;
}


/* as flush_gpu_chunk(), but builds this chunk while the previous one folds */
static void
pipeline_flush(struct record_data **chunk,
               int                  n,
               struct options      *opt)
{
  struct gpu_batch   *b;
  struct builder_arg  a;
  pthread_t           th;

  if (n <= 0)
    return;

  /* not when the output path builds compounds of its own, see output_needs_compound() */
  if ((!fits_build_pipeline(chunk, n, opt)) || (output_needs_compound(opt))) {
    /* the chunk that is built and waiting goes first, so that only one is resident */
    pipeline_drain(opt);
    flush_gpu_chunk(chunk, n, opt);
    return;
  }

  b        = (struct gpu_batch *)vrna_alloc(sizeof(*b));
  memset(b, 0, sizeof(*b));
  b->n     = n;
  /* the caller reuses its array on return, so the batch owns a copy of the pointers */
  b->chunk = (struct record_data **)vrna_alloc(sizeof(void *) * n);
  memcpy(b->chunk, chunk, sizeof(void *) * n);

  a.b   = b;
  a.opt = opt;

  /* account for the chunk being built while the folding chunk sizes its backtrack workers */
  vrna_budget_held(chunk_host_of(b->chunk, n, NULL));

  if (pthread_create(&th, NULL, builder_main, &a) != 0) {
    vrna_budget_held(0);
    /* no thread available: build inline */
    build_gpu_batch(b, opt);
    pipeline_drain(opt);
    g_pending = b;
    return;
  }

  /* the previous chunk folds on the device while b is built on the builder thread */
  pipeline_drain(opt);

  pthread_join(th, NULL);   /* a lives on this stack frame */
  vrna_budget_held(0);

  g_pending = b;
}


/* chunk accumulator; reset by gpu_batch_begin() for every input stream */
static struct record_data **gpu_chunk;
static int                   gpu_chunk_n;
static unsigned long long    gpu_chunk_cells;   /* matrix cells in the chunk so far */
static int                   gpu_chunk_cap;   /* allocated slots in gpu_chunk[] */
static size_t                chunk_usable_bytes;
static int                   chunk_started;
static size_t                chunk_bytes;       /* device bytes of its records' own lengths */
static size_t                chunk_host;        /* estimated host bytes of the chunk's compounds */
static size_t                chunk_host_lmax;   /* and its longest record */

/*
 * The device is probed by the first record of an input stream. Interactive input is
 * never held: each record is its own chunk and is folded at once.
 */
#define GPU_MODE_OFF      0   /* settled on the CPU: not requested, no device, or declined */
#define GPU_MODE_PENDING  1   /* may use the device; not reached yet */
#define GPU_MODE_ON       2

static int                   gpu_mode;
static int                   gpu_interactive;   /* stdin is a terminal */


static void
gpu_batch_begin(struct options *opt,
                int            interactive)
{
  const char *why = NULL;

  gpu_chunk = NULL;
  gpu_chunk_n = 0;
  gpu_chunk_cells = 0;
  gpu_chunk_cap = 0;
  chunk_usable_bytes = 0;
  chunk_started = 0;
  chunk_bytes = 0;
  chunk_host = 0;
  chunk_host_lmax = 0;
  gpu_mode = GPU_MODE_OFF;
  gpu_interactive = interactive;

  /* not requested: the CPU path, without touching CUDA */
  if (!opt->cuda) {
    gpu_mode = GPU_MODE_OFF;
  } else if (!gpu_path_usable(opt, &why)) {
    /* these options cannot use the device */
    gpu_mode = GPU_MODE_OFF;
    vrna_log_info("--cuda is not used (%s); defaulting to CPU-only", why);
  } else {
    gpu_mode = GPU_MODE_PENDING;
  }
}


/*
 * reach the device: probe it and warn if there is none. Called at most once per
 * input stream by gpu_batch_offer(); sets gpu_mode and returns whether the device is used
 */
static int no_device_said = 0;

static int
gpu_activate(void)
{
  if (vrna_cuda_devices() > 0) {
    gpu_mode = GPU_MODE_ON;
    return 1;
  }

  /* once per run, not once per input file */
  if (!no_device_said) {
    no_device_said = 1;
    vrna_log_warning("no usable CUDA device; defaulting to CPU-only");
  }

  gpu_mode = GPU_MODE_OFF;
  return 0;
}


/*
 * add a record to the chunk, flushing the chunk first when the record does not fit.
 * Returns GPU_BATCH_TAKEN, or GPU_BATCH_TOO_BIG when free VRAM cannot hold the record alone
 */
static int
offer_into_chunk(struct record_data *record,
                 struct options     *opt)
{
  const unsigned int this_len = (unsigned int)strlen(record->sequence);

  int    need_flush;

  /* VRAM and the cell cap, by the VRAM plan; a record larger than the cap folds alone */
  need_flush = (!chunk_started) ||
               (!vrna_cuda_vram_admits(gpu_chunk_n, chunk_bytes, (int)chunk_host_lmax,
                                     gpu_chunk_cells, (int)this_len, chunk_usable_bytes));

  /*
   * host memory: chunk width is given up last, so a record joins while the chunk
   * fits at one backtrack worker and without the build pipeline
   */
  {
    if (gpu_chunk_n > 0) {
      const size_t lmax = (this_len > chunk_host_lmax) ? this_len : chunk_host_lmax;
      /* on top of what is resident: this chunk's compounds, not yet built, and one worker */
      const size_t extra = chunk_host + vrna_budget_compound_bytes(this_len) +
                           vrna_budget_worker_bytes(lmax);

      if (vrna_budget_ram_over(extra))
        need_flush = 1;
    }
  }

  if (need_flush) {
    pipeline_flush(gpu_chunk, gpu_chunk_n, opt);
    gpu_chunk_n = 0;
    chunk_host = chunk_host_lmax = 0;
    gpu_chunk_cells = 0;

    /* queried after the flush, which tears the device state down, so this sees free VRAM */
    chunk_usable_bytes = vrna_cuda_usable_bytes();
    chunk_started      = 1;
    chunk_bytes        = 0;

    /* after vrna_cuda_usable_bytes(), which chooses the fML storage width */
    const size_t need = vrna_cuda_bytes_per_chunk(1, (int)this_len) +
                        vrna_cuda_bytes_per_record((int)this_len);

    if (need > chunk_usable_bytes) {
      /*
       * over the VRAM budget: within what is free the record folds alone, the chunk
       * being sized to exactly this record; over the free limit it goes to the host
       */
      if (need > vrna_cuda_usable_bytes_soft())
        return GPU_BATCH_TOO_BIG;

      chunk_usable_bytes = need;
    }
  }

  /* the chunk size follows from bytes and is not known in advance */
  if (gpu_chunk_n == gpu_chunk_cap) {
    gpu_chunk_cap = gpu_chunk_cap ? gpu_chunk_cap * 2 : 64;
    gpu_chunk     = (struct record_data **)vrna_realloc(gpu_chunk,
                                                        sizeof(void *) * gpu_chunk_cap);
  }
  chunk_bytes += vrna_cuda_bytes_per_record((int)this_len);
  chunk_host  += vrna_budget_compound_bytes(this_len);
  if (this_len > chunk_host_lmax)
    chunk_host_lmax = this_len;
  if ((gpu_chunk_n == 0) && (vrna_budget_ram_limit() != SIZE_MAX)) {
    /* one record alone over what the host has free: warn and fold it */
    const size_t need = vrna_budget_rss() + chunk_host +
                        vrna_budget_worker_bytes(this_len);
    const size_t lim  = vrna_budget_ram_limit();
    static int   warned = 0;

    if ((need > lim) && (warned++ < 5))
      vrna_log_warning("a %u nt record needs ~%.0f MB of host memory, over the %.0f MB "
                       "the host has free; folding it anyway",
                       this_len,
                       (double)need / 1048576.0,
                       (double)lim / 1048576.0);
  }

  gpu_chunk[gpu_chunk_n++] = record;
  gpu_chunk_cells += (unsigned long long)this_len *
                     ((unsigned long long)this_len + 1ull) / 2ull;

  return GPU_BATCH_TAKEN;
}


/* fold the chunk at once and wait for it, so that an interactive user sees the result */
static void
flush_chunk_now(struct options *opt)
{
  pipeline_flush(gpu_chunk, gpu_chunk_n, opt);
  pipeline_drain(opt);
  gpu_chunk_n     = 0;
  chunk_bytes     = 0;
  chunk_host      = chunk_host_lmax = 0;
  gpu_chunk_cells = 0;
  chunk_started   = 0;
}


static int
gpu_batch_offer(struct record_data *record,
                struct options     *opt)
{
  int r;

  if (gpu_mode == GPU_MODE_OFF)
    return GPU_BATCH_NOT_TAKEN;

  /* the first record of an input stream probes the device */
  if ((gpu_mode == GPU_MODE_PENDING) && (!gpu_activate()))
    return GPU_BATCH_NOT_TAKEN;

  /* records of a declined chunk that no job has taken join this chunk */
  if (pending_n > 0)
    pending_take(opt, 0);

  r = offer_into_chunk(record, opt);

  /* a terminal is never kept waiting: the record is its own chunk */
  if ((gpu_interactive) && (r == GPU_BATCH_TAKEN))
    flush_chunk_now(opt);

  return r;
}


static void
gpu_batch_end(struct options *opt)
{
  if (gpu_mode == GPU_MODE_ON) {
    pending_take(opt, 0);
    pipeline_flush(gpu_chunk, gpu_chunk_n, opt);
    /* the pipeline leaves the last chunk built but not folded */
    pipeline_drain(opt);
    pending_take(opt, 1);

    free(gpu_chunk);
  }
}
