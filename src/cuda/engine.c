/*
 *  Entry point of the CUDA MFE backend, vrna_mfe_cuda(), and the guard that
 *  decides which fold compounds the device may process
 *
 *  This file contains no CUDA code. The guard lists what the device supports
 *  and refuses anything else, since a fold compound with a feature the device
 *  recursions lack would yield a wrong structure instead of an error.
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

#include "ViennaRNA/utils/basic.h"
#include "ViennaRNA/utils/log.h"
#include "ViennaRNA/model.h"
#include "ViennaRNA/params/constants.h"
#include "ViennaRNA/fold_compound.h"
#include "ViennaRNA/grammar/mfe.h"
#include "ViennaRNA/mfe/global.h"
#include "ViennaRNA/constraints/hard.h"
#include "ViennaRNA/constraints/soft.h"


#include "mfe_cuda.h"
#include "cuda_internal.h"


/* implemented in device.cu */
unsigned int vrna_cuda_device_count(void);
size_t       vrna_cuda_struct_size_dev(int which);

/*
 *  A CUDA context does not survive fork(). The first process that reaches CUDA
 *  through this file owns it. Any other process, i.e. a forked child, is told
 *  that there is no device, and its batches are left to the host.
 */
#include <unistd.h>
static pid_t cuda_owner_pid = 0;

PRIVATE int
cuda_process_ok(void)
{
  pid_t       me   = getpid();

  if (cuda_owner_pid == 0)
    cuda_owner_pid = me;

  return cuda_owner_pid == me;
}


/*
 *  A failed CUDA call can leave the device in a state that no later call recovers
 *  from, so after the first one the device is not used again
 */
static pthread_mutex_t  cuda_failed_mutex = PTHREAD_MUTEX_INITIALIZER;
static int              cuda_failed       = 0;


PUBLIC void
vrna_cuda_fail(const char *where,
               const char *error)
{
  int first;

  pthread_mutex_lock(&cuda_failed_mutex);
  first       = !cuda_failed;
  cuda_failed = 1;
  pthread_mutex_unlock(&cuda_failed_mutex);

  if (first)
    vrna_log_warning("CUDA error (%s): %s; defaulting to CPU-only", where, error);
}


PUBLIC int
vrna_cuda_failed(void)
{
  int failed;

  pthread_mutex_lock(&cuda_failed_mutex);
  failed = cuda_failed;
  pthread_mutex_unlock(&cuda_failed_mutex);

  return failed;
}


PUBLIC unsigned int
vrna_cuda_devices(void)
{
  if ((!cuda_process_ok()) || (vrna_cuda_failed()))
    return 0;

  return vrna_cuda_device_count();
}


PUBLIC unsigned int
vrna_cuda_engine_supports(vrna_fold_compound_t  *fc,
                          const char            **reason)
{
  const char  *why = NULL;
  vrna_md_t   *md;

#define DECLINE(msg) do { why = (msg); goto done; } while (0)

  if (fc == NULL)
    DECLINE("no fold compound");

  /* comparative folding uses different recursions */
  if (fc->type != VRNA_FC_TYPE_SINGLE)
    DECLINE("not a single-sequence fold compound");

  /* multiple strands require the fms5/fms3 arrays and strand bookkeeping */
  if (fc->strands > 1)
    DECLINE("multiple strands");

  md = &(fc->params->model_details);

  /* G-quadruplexes require a backtracking that keeps their layout, which is not exported */
  if (md->gquad)
    DECLINE("G-quadruplexes");

  /* circular RNA requires the circular post-processing, which is private to the library */
  if (md->circ)
    DECLINE("circular RNA");

  /*
   *  dangle model 1 requires a second generation of the multibranch helper
   *  array, which the device does not keep, and model 3 adds coaxial stacking
   */
  if ((md->dangles != 0) && (md->dangles != 2))
    DECLINE("dangle model 1 or 3 (0 and 2 are accelerated)");

  /* the device implements the linear multibranch loop model only */
  if (md->logML)
    DECLINE("logarithmic multibranch loop scaling");

  /* the device code assumes the default energy set */
  if (md->energy_set != 0)
    DECLINE("non-default energy set");

  /* the kernels are compiled for the default minimum loop size */
  if (md->min_loop_size != TURN)
    DECLINE("minimum loop size other than 3");

  /* the device has no recursion for structures without lonely pairs */
  if (md->noLP)
    DECLINE("noLP");

  /* the device adds no salt correction */
  if (md->salt != VRNA_MODEL_DEFAULT_SALT)
    DECLINE("salt correction");

  /*
   *  A sliding-window fold uses another matrix layout. It is recognized by its
   *  hard constraints, since md->window_size is set for global folds as well.
   */
  if ((fc->hc != NULL) && (fc->hc->type != VRNA_HC_DEFAULT))
    DECLINE("sliding window hard constraints");

  /* soft constraints and hard constraint callbacks are host functions no kernel can call */
  if (fc->sc != NULL)
    DECLINE("soft constraints");

  if ((fc->hc != NULL) && (fc->hc->f != NULL))
    DECLINE("hard constraint callback");

  /* the device derives the allowed pairs from the sequence */
  if ((fc->hc != NULL) && (fc->hc->depot != NULL))
    DECLINE("hard constraints");

  /* domains contribute through host callbacks as well */
  if (fc->domains_up != NULL)
    DECLINE("unstructured domains (ligand motifs)");

  if (fc->domains_struc != NULL)
    DECLINE("structured domains");

  /* auxiliary grammar rules are host callbacks */
  if (fc->aux_grammar != NULL)
    DECLINE("auxiliary grammar rules");

done:
#undef DECLINE

  if (reason)
    *reason = why;

  return (why == NULL) ? 1 : 0;
}


/* end of the chunk that starts at start: as many fold compounds as fit into usable bytes */
static size_t
engine_chunk_end(vrna_fold_compound_t       **fcs,
                 size_t                     n,
                 size_t                     start,
                 size_t                     usable)
{
  size_t              end   = start;
  size_t              bytes = 0;
  int                 lmax  = 0;
  unsigned long long  cells = 0;

  while ((end < n) &&
         vrna_cuda_vram_admits((int)(end - start), bytes, lmax, cells, (int)fcs[end]->length,
                               usable)) {
    bytes += vrna_cuda_bytes_per_record((int)fcs[end]->length);
    if ((int)fcs[end]->length > lmax)
      lmax = (int)fcs[end]->length;
    cells += (unsigned long long)fcs[end]->length * ((unsigned long long)fcs[end]->length +
                                                     1ull) / 2ull;
    end++;
  }

  return end;
}



/* check once that host and device code agree on the size of the structures they share */
PRIVATE int
cuda_layout_agrees(void)
{
  static int verdict = -1;

  if (verdict < 0) {
    const size_t host[3] = {
      sizeof(vrna_fold_compound_t), sizeof(vrna_md_t), sizeof(vrna_param_t)
    };
    const char   *name[3] = {
      "vrna_fold_compound_t", "vrna_md_t", "vrna_param_t"
    };
    int          i;

    verdict = 1;
    for (i = 0; i < 3; i++) {
      const size_t dev = vrna_cuda_struct_size_dev(i);

      if (dev != host[i]) {
        vrna_log_error("%s has %zu bytes in the host code and %zu in the CUDA code, which were "
                       "compiled with different configurations. The CUDA backend is disabled.",
                       name[i],
                       host[i],
                       dev);
        verdict = 0;
      }
    }
  }

  return verdict;
}


/*
 *  The device holds one set of energy parameters and one model for a batch. Whether
 *  two parameter sets agree in what the device and the backtracking read.
 */
PRIVATE int
params_agree(const vrna_param_t *a,
             const vrna_param_t *b)
{
  const vrna_md_t *ma     = &(a->model_details);
  const vrna_md_t *mb     = &(b->model_details);
  const size_t    tables  = offsetof(vrna_param_t, model_details) -
                            offsetof(vrna_param_t, stack);

  if (a == b)
    return 1;

  return (memcmp(a->stack, b->stack, tables) == 0) &&
         (ma->dangles == mb->dangles) &&
         (ma->special_hp == mb->special_hp) &&
         (ma->noGU == mb->noGU) &&
         (ma->noGUclosure == mb->noGUclosure) &&
         (ma->uniq_ML == mb->uniq_ML) &&
         (ma->backtrack == mb->backtrack) &&
         (ma->backtrack_type == mb->backtrack_type) &&
         (memcmp(ma->pair, mb->pair, sizeof(ma->pair)) == 0) &&
         (memcmp(ma->rtype, mb->rtype, sizeof(ma->rtype)) == 0);
}


PUBLIC int
vrna_mfe_cuda(vrna_fold_compound_t  **fcs,
              size_t                n,
              char                  **structures,
              float                 *energies)
{
  const char  *reason = NULL;
  size_t      i;

  if ((fcs == NULL) || (n == 0) || (structures == NULL) || (energies == NULL))
    return 0;

  if ((vrna_cuda_devices() == 0) || (!cuda_layout_agrees()))
    return 0;

  /* forked child, see cuda_process_ok() */
  if (!cuda_process_ok())
    return 0;

  /* decline the entire batch unless each fold compound is supported and all agree */
  for (i = 0; i < n; i++) {
    if (!vrna_cuda_engine_supports(fcs[i], &reason))
      return 0;

    if (!params_agree(fcs[0]->params, fcs[i]->params))
      return 0;
  }

  /*
   *  Process the batch in chunks that fit into device memory. Results keep their
   *  positions in structures[] and energies[]. A fold compound that does not fit
   *  on its own is processed on the host.
   */
  {
    size_t                    start   = 0;
    int                       written = 0;   /* a result has been stored */

    while (start < n) {
      size_t  usable  = vrna_cuda_usable_bytes();
      size_t  end     = engine_chunk_end(fcs, n, start, usable);

      if (end == start) {
        const size_t need = vrna_cuda_bytes_per_chunk(1, (int)fcs[start]->length) +
                            vrna_cuda_bytes_per_record((int)fcs[start]->length);

        if (need > vrna_cuda_usable_bytes_soft()) {
          /* too large for the device on its own */
          energies[start] = vrna_mfe(fcs[start], structures[start]);
          written         = 1;
          start++;
          continue;
        }

        /* exceeds the memory budget but fits into free memory: warn, process it alone */
        vrna_cuda_vram_over_budget(need, usable);
        end = start + 1;
      }

      if (!vrna_cuda_chunk_mfe((int)(end - start), fcs + start, structures + start,
                             energies + start)) {
        /* decline unless part of the batch is done; then this chunk is folded here */
        if (!written) {
          vrna_cuda_md_teardown();
          vrna_cuda_int_loop_teardown();
          vrna_cuda_hp_mb_teardown();
          return 0;
        }

        for (i = start; i < end; i++)
          energies[i] = vrna_mfe(fcs[i], structures[i]);
      }

      written = 1;

      /* release the device buffers before the next chunk is sized */
      vrna_cuda_md_teardown();
      vrna_cuda_int_loop_teardown();
      vrna_cuda_hp_mb_teardown();
      start = end;
    }
  }

  /*
   *  Device buffers are allocated once and sized for the chunk that allocates
   *  them. They are released here, since a later batch would reuse them otherwise.
   */
  vrna_cuda_md_teardown();
  vrna_cuda_int_loop_teardown();
  vrna_cuda_hp_mb_teardown();

  return 1;
}
