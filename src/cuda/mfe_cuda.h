#ifndef VIENNA_RNA_PACKAGE_MFE_CUDA_H
#define VIENNA_RNA_PACKAGE_MFE_CUDA_H

#include "ViennaRNA/fold_compound.h"

/**
 *  @file     mfe_cuda.h
 *  @brief    A CUDA backend for batch MFE prediction
 */

/* the number of usable CUDA devices */
unsigned int  vrna_cuda_devices(void);

/*
 *  Compute the MFE structures and energies of n fold compounds on the device; they
 *  equal those of vrna_mfe(). Returns non-zero if the entire batch has been processed.
 *  Returns 0, with structures and energies untouched, if there is no usable device,
 *  one of the fold compounds is not supported, their energy parameters or model
 *  details differ, or the device does not have the memory the batch needs; the caller
 *  then has to use vrna_mfe(). The device memory of a chunk of the batch is allocated
 *  at once, before anything is computed. An error of the device after that is
 *  reported through vrna_log_error() and ends the program.
 *
 *  The function is not reentrant: the device state of a batch is global, so one thread
 *  at a time may call it.
 *
 *  Unlike vrna_mfe(), the function does not set uniq_ML, and of the matrices of a fold
 *  compound it leaves f5 only, and fM1 if the model details have uniq_ML set: c and fML
 *  are released and fM2_real is not filled.
 */
int
vrna_mfe_cuda(vrna_fold_compound_t  **fcs,
              size_t                n,
              char                  **structures,
              float                 *energies);

/* non-zero if fc is supported; otherwise *reason names the first unsupported feature */
unsigned int
vrna_cuda_engine_supports(vrna_fold_compound_t  *fc,
                          const char            **reason);

/*
 *  Budget: an upper limit for device memory. A specification is a number of MB or a
 *  share of the device: "quarter", "half", "threequarter" or "full" (no limit, the
 *  default).
 */

/* returns 0 if spec is invalid, and keeps the budget; spec NULL returns to the default */
int
vrna_budget_vram_set(const char *spec);

/* the budget in bytes, SIZE_MAX without a limit */
size_t  vrna_budget_vram(size_t device_total);

/* upper estimates of the host memory of a fold compound and of a backtracking thread */
size_t  vrna_budget_compound_bytes(size_t length);
size_t  vrna_budget_worker_bytes(size_t length);

/* host memory the caller holds besides the chunk being backtracked; 0 releases */
void    vrna_budget_held(size_t bytes);

size_t  vrna_budget_held_total(void);

/* resident set size; memory the process may still allocate; their sum, SIZE_MAX if unknown */
size_t  vrna_budget_rss(void);
size_t  vrna_budget_ram_room(void);
size_t  vrna_budget_ram_limit(void);

/* non-zero if an allocation exceeds vrna_budget_ram_room() */
int     vrna_budget_ram_over(size_t extra);

/* the number of backtracking threads, 1 to want, that fit into the host memory limit */
int
vrna_budget_workers(int     want,
                    size_t  need_now,
                    size_t  max_length);

#endif
