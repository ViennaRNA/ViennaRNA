/*
 *  CUDA MFE backend: the host side of a batch fold
 *
 *  Derived from mfe.c (c Ivo Hofacker, Christoph Flamm; original implementation
 *  by Walter Fontana; g-quadruplex support and threadsafety by Ronny Lorenz)
 *
 *  Based on code by W. B. Langdon (2017, 2018)
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <ctype.h>
#include <string.h>
#include <limits.h>
#include <pthread.h>
#include <unistd.h>

#include "ViennaRNA/utils/log.h"
#include "ViennaRNA/utils/basic.h"
#include "ViennaRNA/utils/strings.h"
#include "ViennaRNA/utils/structures.h"
#include "ViennaRNA/params/default.h"
#include "ViennaRNA/datastructures/basic.h"
#include "ViennaRNA/model.h"
#include "ViennaRNA/params/basic.h"
#include "ViennaRNA/constraints/basic.h"
#include "ViennaRNA/constraints/hard.h"
#include "mfe_cuda.h"
#include "ViennaRNA/constraints/soft.h"
#include "ViennaRNA/structured_domains.h"
#include "ViennaRNA/fold_compound.h"
#include "ViennaRNA/mfe/exterior.h"
#include "ViennaRNA/mfe/global.h"
#include "ViennaRNA/backtrack/global.h"
#include "ViennaRNA/mfe/multibranch.h"

#include "cuda_internal.h"

PRIVATE void
chunk_fill_arrays(const int nfiles, vrna_fold_compound_t **VC, int* Energy,
                  const size_t *row_off_H, const size_t *tri_off_H);


/*
#################################
# PRIVATE VARIABLES             #
#################################
*/


/*
 * fML on the device is int32 or a 16-bit offset from a baseline per block of FML_BLK
 * entries, bounded by FML_BLK / 2 stacked pairs times the most negative stacking
 * energy. The choice is fixed before vrna_cuda_md_setup() allocates the buffers.
 */

/* set when the loaded parameters or the model cannot use int16; stays set for the process */
static int g_fml_int16_unsafe = 0;
static int g_fml_int16_auto   = -1;   /* -1 undecided */

/* int16 unless vrna_cuda_fml_int16_auto_decide() chose int32 */
PUBLIC int
vrna_cuda_fml_int16(void) {
  return !g_fml_int16_unsafe && (g_fml_int16_auto != 0);
}

/*
 * Automatic choice: int16 when a chunk at the cell cap would not fit as int32, int32
 * otherwise. Sizes read before the decision assume int16, which is safe: int32 is
 * chosen only when a full chunk fits.
 */
PUBLIC void
vrna_cuda_fml_int16_auto_decide(const size_t usable_bytes, const size_t full_cap_bytes32)
{
  g_fml_int16_auto = (full_cap_bytes32 > usable_bytes) ? 1 : 0;
}

/*
 * check the offset bound (blk / 2) * |worst_stack| against 16 bits on the host, before
 * any buffer is allocated, since a parameter file may replace the stacking energies.
 * The bound counts stacking only; the pack kernel keeps a range check for the rest.
 */
PUBLIC void
vrna_cuda_fml_int16_vet_params(const int worst_stack, const int blk) {
  const long long bound = (long long)(blk/2) * (long long)(worst_stack < 0 ? -worst_stack
                                                                           : worst_stack);
  /* called for every batch: the parameters may differ between batches */
  if(g_fml_int16_unsafe) return;
  if(bound <= 32766) return;

  g_fml_int16_unsafe = 1;
}

/*
#################################
# PRIVATE FUNCTION DECLARATIONS #
#################################
*/

/*
#################################
# BEGIN OF FUNCTION DEFINITIONS #
#################################
*/

/* trace the structure of one record from its filled matrices */
PRIVATE float
backtrack_record(vrna_fold_compound_t *vc,
                 const int            energy,
                 char                 *structure)
{
  char            *ss;
  vrna_bp_stack_t *bp;
  const int       length = (int)vc->length;

  if (vc->stat_cb)
    vc->stat_cb(vc, VRNA_STATUS_MFE_POST, vc->auxdata);

  if ((structure) && (vc->params->model_details.backtrack)) {
    bp = (vrna_bp_stack_t *)vrna_alloc(sizeof(vrna_bp_stack_t) * (4 * (1 + length / 2)));

    vrna_backtrack_from_intervals(vc, bp, NULL, 0);

    ss = vrna_db_from_bp_stack(bp, length);
    strncpy(structure, ss, length + 1);
    free(ss);
    free(bp);
  }

  if (vc->params->model_details.backtrack_type == 'C')
    return (float)vc->matrices->c[vc->jindx[length] + 1] / 100.;
  else if (vc->params->model_details.backtrack_type == 'M')
    return (float)vc->matrices->fML[vc->jindx[length] + 1] / 100.;

  return (float)energy / 100.;
}

/*
 * Backtracking runs on a pool of threads. A worker touches only the record it
 * claimed, so the claim counter is the only shared state. The pool is sized from the
 * online cores, at most BT_AUTO_WORKERS_MAX. Sizing it jointly from the threads of the
 * caller, the cores and the devices is the next step.
 */
#define BT_AUTO_WORKERS_MAX 8

PRIVATE int
backtrack_thread_count(const int nfiles) {
  long hw = sysconf(_SC_NPROCESSORS_ONLN);
  int  n;
  if(hw < 1) hw = 1;
  n = (int)hw;
  if(n > BT_AUTO_WORKERS_MAX) n = BT_AUTO_WORKERS_MAX;
  if(n < 1) n = 1;
  if(n > nfiles) n = nfiles;
  return n;
}

/* a reusable c and fML pair per worker, sized for the longest record of the chunk */
typedef struct {
  int    *c;
  int    *fML;
  size_t  cells;   /* capacity of each, in ints */
  /* staging buffer of the int16 fML fetch, NULL while fML is int32 on the device */
  short  *fml16;
  size_t  fml16_cells;
  int     w;       /* index of the transfer stream */
} bt_scratch_t;

PRIVATE void
bt_scratch_free(bt_scratch_t *sc) {
  free(sc->c);
  free(sc->fML);
  free(sc->fml16);
  sc->c = sc->fML = NULL;
  sc->fml16 = NULL;
  sc->cells = sc->fml16_cells = 0;
}

PRIVATE void
bt_scratch_ensure(bt_scratch_t *sc, const size_t cells) {
  if(sc->cells >= cells)
    return;

  /* not zeroed: the fetch overwrites the whole triangle */
  bt_scratch_free(sc);
  sc->c   = (int *) malloc(sizeof(int) * cells);
  sc->fML = (int *) malloc(sizeof(int) * cells);
  if((!sc->c) || (!sc->fML)) {
    vrna_log_error("backtrack scratch: allocation of %zu ints failed",
                   cells);
    exit(EXIT_FAILURE);
  }
  sc->cells = cells;
}

/* the pool only grows and is kept for the life of the process */
static bt_scratch_t *g_bt_pool   = NULL;
static int           g_bt_pool_n = 0;

PRIVATE bt_scratch_t *
bt_pool_get(const int n) {
  if(n > g_bt_pool_n) {
    g_bt_pool = (bt_scratch_t *) vrna_realloc(g_bt_pool, sizeof(bt_scratch_t) * n);
    memset(g_bt_pool + g_bt_pool_n, 0, sizeof(bt_scratch_t) * (n - g_bt_pool_n));
    g_bt_pool_n = n;
  }
  for(int t=0; t<n; t++) {
    g_bt_pool[t].w       = t;
  }
  vrna_cuda_xfer_begin(n);
  return g_bt_pool;
}

/* size all scratch for the longest record, on one thread, before the workers start */
PRIVATE void
bt_pool_prepare(bt_scratch_t *pool, const int n, const int nfiles,
                vrna_fold_compound_t **VC) {
  size_t cells_max = 0;

  for(int i=0; i<nfiles; i++) {
    const size_t len   = (size_t)VC[i]->length;
    const size_t cells = (len + 1)*(len + 2)/2;
    if(cells > cells_max) cells_max = cells;
  }
  if(cells_max == 0) return;

  for(int t=0; t<n; t++)
    bt_scratch_ensure(&pool[t], cells_max);
}

typedef struct {
  vrna_fold_compound_t **VC;
  char                 **Structure;
  int                         *energy;
  float                        *EN;
  int                           nfiles;
  int                          *next_i; /* shared work-claim counter */
  const size_t                *tri_off_H;
} backtrack_pool_args_t;

typedef struct {
  backtrack_pool_args_t *shared;
  bt_scratch_t          *sc;
} backtrack_thread_arg_t;

/*
 * attach a scratch pair to record idx and fetch its c and fML triangles from the
 * device, where they start at tri_off_H[slot]
 */
PRIVATE void
backtrack_fetch_slot(backtrack_pool_args_t *a, const int idx, const int slot, bt_scratch_t *sc) {
  vrna_fold_compound_t *vc = (vrna_fold_compound_t *) a->VC[idx];
  const size_t lo    = a->tri_off_H[slot];
  /* Indx(i, j) does not depend on the length: the cell count is that of the record */
  const size_t len   = (size_t)vc->length;
  const size_t cells = (len + 1)*(len + 2)/2;

  bt_scratch_ensure(sc, cells);
  vc->matrices->c   = sc->c;
  vc->matrices->fML = sc->fML;

  vrna_cuda_fetch_c(sc->c,   lo, cells, sc->w);
  /* int16 fML is widened to int here; the baselines are found by record index */
  vrna_cuda_fetch_fML(sc->fML, lo, cells, slot, sc->w, &sc->fml16, &sc->fml16_cells);
}

/* host work after the fetch: fM1, the exterior loop, the energy and the backtrack */
PRIVATE void
backtrack_finish_slot(backtrack_pool_args_t *a, const int idx, bt_scratch_t *sc) {
  vrna_fold_compound_t *vc  = (vrna_fold_compound_t *) a->VC[idx];
  const size_t          len = (size_t)vc->length;

  /* after a failed CUDA call the fetched matrices are not used, see vrna_cuda_chunk_mfe() */
  if (vrna_cuda_failed()) {
    vc->matrices->c   = NULL;
    vc->matrices->fML = NULL;
    return;
  }

  /*
   * fM1 is not computed by the sweep, since the MFE recursion does not read it.
   * With uniq_ML it is rebuilt here from c in the loop order of mfe.c, for
   * callers that read it afterwards
   */
  if ((vc->params->model_details.uniq_ML) &&
      (vc->matrices->fM1)) {
    int       *fM1  = vc->matrices->fM1;
    const int *indx = vc->jindx;
    int       i, j;

    for (i = 1; i <= (int)len; i++)
      fM1[indx[i] + i] = INF;

    for (i = (int)len - 1; i >= 1; i--)
      for (j = i + 1; j <= (int)len; j++)
        fM1[indx[j] + i] = vrna_mfe_multibranch_m1(vc, (unsigned int)i, (unsigned int)j);
  }

  vrna_mfe_exterior_f5(vc);
  a->energy[idx] = vc->matrices->f5[vc->length];

  a->EN[idx] = backtrack_record(vc, a->energy[idx], a->Structure[idx]);

  /* the scratch is pooled */
  vc->matrices->c   = NULL;
  vc->matrices->fML = NULL;
}

PRIVATE void
backtrack_one(backtrack_pool_args_t *a, const int idx, bt_scratch_t *sc) {
  backtrack_fetch_slot(a, idx, idx, sc);   /* one record per buffer */
  backtrack_finish_slot(a, idx, sc);
}

PRIVATE void *
backtrack_worker(void *arg) {
  backtrack_thread_arg_t *t = (backtrack_thread_arg_t *) arg;
  int idx;
  while((idx = __sync_fetch_and_add(t->shared->next_i, 1)) < t->shared->nfiles)
    backtrack_one(t->shared, idx, t->sc);
  return NULL;
}

/* the device buffers of a record are sized to its own length */
PRIVATE void
compute_batch_offsets(const int nfiles, vrna_fold_compound_t **VC,
                       size_t* row_off_H, size_t* tri_off_H) {
  row_off_H[0] = 0;
  tri_off_H[0] = 0;
  for(int H=0; H<nfiles; H++) {
    const size_t len = (size_t)VC[H]->length;
    row_off_H[H+1] = row_off_H[H] + (len + 1);
    tri_off_H[H+1] = tri_off_H[H] + (len + 1)*(len + 2)/2;
  }
}

/* the exclusive prefix sums of the per-record widths of a row */
PRIVATE void
compute_flatten_offsets(const int nfiles, const size_t* width_H, size_t* flat_off_H) {
  flat_off_H[0] = 0;
  for(int H=0; H<nfiles; H++) flat_off_H[H+1] = flat_off_H[H] + width_H[H];
}

/* fetch, finish and backtrack all records of a chunk */
PRIVATE void
backtrack_all(const int nfiles, vrna_fold_compound_t **VC,
              char **Structure, int *energy, float *EN,
              const size_t *tri_off_H) {
  int i;
  /*
   * with a memory limit: what the process holds is its resident set less the scratch
   * pool about to be reused, plus what the driver still holds beside it
   */
  size_t max_len = 0;
  for(int H = 0; H < nfiles; H++)
    if((size_t)VC[H]->length > max_len) max_len = VC[H]->length;
  size_t need_now = 0;
  if(vrna_budget_ram_limit() != SIZE_MAX) {
    size_t pool = 0;
    for(int t = 0; t < g_bt_pool_n; t++)
      pool += g_bt_pool[t].cells * sizeof(int) *
              ((g_bt_pool[t].c ? 1 : 0) + (g_bt_pool[t].fML ? 1 : 0));
    const size_t rss = vrna_budget_rss();
    need_now = ((rss > pool) ? rss - pool : 0) + vrna_budget_held_total();
  }
  /* the memory limit may reduce the pool */
  const int n_bt_threads =
    vrna_budget_workers(backtrack_thread_count(nfiles), need_now, max_len);
  int next_i = 0;
  backtrack_pool_args_t targ = { VC, Structure, energy, EN, nfiles, &next_i, tri_off_H };
  bt_scratch_t *pool = bt_pool_get(n_bt_threads);
  bt_pool_prepare(pool, n_bt_threads, nfiles, VC);
  if(n_bt_threads <= 1) {
    for(i=0;i<nfiles;i++) backtrack_one(&targ, i, &pool[0]);
  } else {
    pthread_t *bt_threads = (pthread_t *) vrna_alloc(sizeof(pthread_t) * n_bt_threads);
    backtrack_thread_arg_t *targs =
      (backtrack_thread_arg_t *) vrna_alloc(sizeof(backtrack_thread_arg_t) * n_bt_threads);
    for(int t=0; t<n_bt_threads; t++) { targs[t].shared = &targ; targs[t].sc = &pool[t]; }
    int started = 0;
    for(; started < n_bt_threads; started++) {
      if(pthread_create(&bt_threads[started], NULL, backtrack_worker, &targs[started]) != 0) {
        vrna_log_warning("pthread_create failed for backtrack worker %d, "
                         "continuing with fewer threads",
                       started);
        break;
      }
    }
    if(started == 0) {
      /* no thread could be created: run serially */
      for(i=0;i<nfiles;i++) backtrack_one(&targ, i, &pool[0]);
    } else {
      for(int t=0; t<started; t++)
        pthread_join(bt_threads[t], NULL);
    }
    free(targs);
    free(bt_threads);
  }
}

/* after a failed CUDA call: the c and fML matrices the host recursions fill */
PRIVATE void
restore_host_matrices(const int nfiles, vrna_fold_compound_t **VC) {
  for(int i = 0; i < nfiles; i++) {
    vrna_mx_mfe_t *mx    = VC[i]->matrices;
    const size_t  len    = (size_t)VC[i]->length;
    const size_t  cells  = (len + 1)*(len + 2)/2;

    if(!mx->c)   mx->c   = (int *) vrna_alloc(sizeof(int) * cells);
    if(!mx->fML) mx->fML = (int *) vrna_alloc(sizeof(int) * cells);
  }
}

/*
 * set the device up for a chunk; called twice, see DEVICE_ALLOC() in cuda_internal.h. Every
 * request for device memory of the chunk is made in here.
 */
PRIVATE void
chunk_setup(const int nfiles, vrna_fold_compound_t **VC, const int turn, const int length,
            const size_t *tri_off_H, const size_t *row_off_H) {
  vrna_cuda_md_setup(nfiles,length,tri_off_H,row_off_H);
  vrna_cuda_int_loop_setup(nfiles,VC, turn, length, tri_off_H, row_off_H);
  vrna_cuda_hp_mb_setup(nfiles,VC, turn, length, row_off_H);
  vrna_cuda_rowtab_reserve(nfiles, length - turn - 1);
}

PUBLIC int
vrna_cuda_chunk_mfe(const int nfiles,
        vrna_fold_compound_t** VC,
        char** Structure,
        float* EN) {

  /* the device buffers are sized for the longest record of the batch */
  int length = 0;
  for(int H=0; H<nfiles; H++)
    if((int)VC[H]->length > length) length = (int)VC[H]->length;
  const vrna_md_t* md = &(VC[0]->params->model_details);
  const int turn      = md->min_loop_size;
  /* check the parameters against the int16 bound before vrna_cuda_md_setup() allocates */
  {
    const vrna_param_t *P = VC[0]->params;
    int worst = 0;
    for(int a=0; a<=NBPAIRS; a++)
      for(int b=0; b<=NBPAIRS; b++) {
        const int v = P->stack[a][b];
        if(v < worst && v > -INF/2) worst = v;
      }
    vrna_cuda_fml_int16_vet_params(worst, FML_BLK);
  }

  size_t *row_off_H = (size_t *)vrna_alloc(sizeof(size_t) * (nfiles + 1));
  size_t *tri_off_H = (size_t *)vrna_alloc(sizeof(size_t) * (nfiles + 1));
  int    *energy    = (int *)vrna_alloc(sizeof(int) * nfiles);
  compute_batch_offsets(nfiles, VC, row_off_H, tri_off_H);

  /*
   * all device memory of the chunk is one allocation: count the requests, allocate
   * their sum, and decline the chunk, with nothing changed, if the device does not
   * have it
   */
  vrna_cuda_arena_count();
  chunk_setup(nfiles, VC, turn, length, tri_off_H, row_off_H);
  if((vrna_cuda_failed()) || (!vrna_cuda_arena_commit())) {
    static int warned = 0;

    if((!warned) && (!vrna_cuda_failed())) {
      warned = 1;
      vrna_log_warning("not enough free device memory for %d sequences; "
                       "the device does not process them",
                       nfiles);
    }

    free(row_off_H); free(tri_off_H); free(energy);
    return 0;
  }

  /* the exterior loop and the backtracking on the host need prepared fold compounds */
  for(int i=0;i<nfiles;i++) {
    if(!vrna_fold_compound_prepare(VC[i], VRNA_OPTION_MFE)){
      /* left to the host path, which reports it */
      free(row_off_H); free(tri_off_H); free(energy);
      return 0;
    }
    /* call user-defined recursion status callback function */
    if(VC[i]->stat_cb){ VC[i]->stat_cb(VC[i], VRNA_STATUS_MFE_PRE, VC[i]->auxdata);}
  }

  chunk_setup(nfiles, VC, turn, length, tri_off_H, row_off_H);
  /* the streams and events of the row schedule, once per chunk */
  vrna_cuda_streams_init();

  /*
   * release c and fML of every record: the sweep does not use the host copies, and
   * backtrack_one() attaches pooled scratch instead
   */
  for(int i=0;i<nfiles;i++) {
    vrna_fold_compound_t *v = (vrna_fold_compound_t *) VC[i];
    free(v->matrices->c);   v->matrices->c   = NULL;
    free(v->matrices->fML); v->matrices->fML = NULL;
  }

  chunk_fill_arrays(nfiles, VC, energy, row_off_H, tri_off_H);
  vrna_cuda_vram_launched();
  if(!vrna_cuda_failed())
    backtrack_all(nfiles, VC, Structure, energy, EN, tri_off_H);

  free(row_off_H); free(tri_off_H); free(energy);

  /* a CUDA call failed during the sweep or the fetch: the chunk is declined */
  if(vrna_cuda_failed()) {
    restore_host_matrices(nfiles, VC);
    return 0;
  }

  return 1;
}

/* chunk_fill_arrays(), the sweep */
#include "fill_arrays.c"