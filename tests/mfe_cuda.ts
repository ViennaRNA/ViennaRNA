#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <ViennaRNA/utils/basic.h>
#include <ViennaRNA/utils/structures.h>
#include <ViennaRNA/model.h>
#include <ViennaRNA/fold_compound.h>
#include <ViennaRNA/constraints/hard.h>
#include <ViennaRNA/constraints/soft.h>
#include <ViennaRNA/mfe/global.h>
#include <ViennaRNA/eval/structures.h>
#include <mfe_cuda.h>

/*
 *  The CUDA backend, vrna_mfe_cuda().
 *
 *  Every comparison is against a fold compound that vrna_mfe() processed on its
 *  own. Where a device is present, each batch test also requires that the backend
 *  accepted the batch, since the fallback yields the same result. Without a device
 *  the backend must decline.
 */

/* random sequences whose MFE structure contains lonely pairs */
static const char *cuda_seqs[] = {
  "UGAGAUUGCUGCCGCCCAGUUGCAUGUGUCAGUCUGGUAACCCCCCAUUUCUGGACAUCGAUUACUUCGGGGACGAGAAAAUUGGAUCUCCGGCUAGUAAGAUGGAGUACAAGGUACUAG",
  "UUGUUCUCGCACAUGACUCGUUCGGUACUGAAUAGUGGCGUUGUACACCCUUCGAAUACUCGAGCAAUCCCCGGAACCACGUUGCCAGAAGGAAAUUCAUGUGUUGUGCCUCAAGACCUA",
  "UAUGCCGAGACAAUGGAUCUUUACGAGCAGACUAGUCGCCGCCAACAGUAAAUACCACAGAUGGAGCAUGAGCAAUGGAAGAUUUCAACUAUAACGUAAUUCGAAGGGGCCUCAUAGCUU",
  "UAUACUGAUGAUCAGUCUGCACGUCGGGAUCGUCGGGUCAAUCCCCACGCCGCCGCAAGAAAUGACAGCACAAGUCUGGAGAGAACACGAGAACCAGGCACAUGACCAGUUGGGAAAAGA",
  "GCUUUGUCCGGGGGCCCUGAGGGACACGAGAGCGGCAAUUACCACAACCGAAUUAACGUAAUUCAGCGAGGUUAAUGGCCGACACGACGGCUGUUCCGGUGCUUAGCGACACAGAGGAAA"
};

#define CUDA_N (sizeof(cuda_seqs) / sizeof(cuda_seqs[0]))

static const char *hc_seqs[] = {
  "ACCCAGACUCUCAGGCCUGGCUGAUAGCCUAGUUGGCACGGACUGACGACUAGACUAAGC",
  "GUUUUGCUUCCGCUAGGGGGAAUCGAACCCUUUUAAACCGAAACAACCGGGAUGUCGCCCGUACGUAUACUUCGUCAACGCUAUUGAUGG",
  "UGUUUUGGGAUGGGUUGGUUGCGUGUAUUGUUUUAGUUGGGUAGUAGGGGGAUCGGCCUGGAUGUGUAGUUCUCG",
  "GAGUUUUUUGGGUGAGUUGGUUAGAUCUGUGGGGUCUAUGUUCUGAUCUGCUUCAGGUUUGUUUUGAGUGCCUGUUGGGCGUUUAUAUUGGGUGUUUGUGUGUUAUGGUUUUAUGGGGGG",
  "AGCUACUCAAACGCACCUGUGUGGUUUACCGAGCUAACGUUCGCUAGCAAAGUGUGUGGCCCGCAUCGUGCUUCUAACUCGGGAGAAUUCUGGUGCAACGCUGCAGUCACGCAGGACGUCAAUCUGACUGAUUCACGAGUGGAUCGGCUU",
  "GGUUUGUUAAUUAGCUUUUGGUGGUUAUUGCGAACGGUGUUAGCGCGGGUUGUGUUUUUGUUUUGUUUGGGUGUUUGGGGCACUUCUGCGCGGUGUCGCAUGGUGUUGGUUGGUGUGUUGUGGUCUCUGUAGUGCGUGGAGGAGUUGUGUUGUUUUGCUUAAUAGUGUCUGUGUUGUAGG"
};

#define HC_N (sizeof(hc_seqs) / sizeof(hc_seqs[0]))

/* an energy vrna_mfe_cuda() does not return */
#define UNTOUCHED 12345.f

static void md_default(vrna_md_t *md)   { (void)md;             }
static void md_dangles0(vrna_md_t *md)  { md->dangles = 0;      }
static void md_dangles1(vrna_md_t *md)  { md->dangles = 1;      }
static void md_dangles3(vrna_md_t *md)  { md->dangles = 3;      }
static void md_gquad(vrna_md_t *md)     { md->gquad = 1;        }
static void md_circ(vrna_md_t *md)      { md->circ = 1;         }
static void md_nolp(vrna_md_t *md)      { md->noLP = 1;         }
static void md_noguclose(vrna_md_t *md) { md->noGUclosure = 1;  }
static void md_uniqml(vrna_md_t *md)    { md->uniq_ML = 1;      }
static void md_salt(vrna_md_t *md)      { md->salt = 0.2;       }
static void md_span(vrna_md_t *md)      { md->max_bp_span = 30; }
static void md_turn(vrna_md_t *md)      { md->min_loop_size = 4; }
static void md_warm(vrna_md_t *md)      { md->temperature = 50.; }
static void md_nogu(vrna_md_t *md)      { md->noGU = 1;         }
static void md_notetra(vrna_md_t *md)   { md->special_hp = 0;   }
static void md_nsp(vrna_md_t *md)       { vrna_md_set_nonstandards(md, "-GA"); }

static vrna_fold_compound_t *
fc_with(const char  *seq,
        void        (*tweak)(vrna_md_t *))
{
  vrna_md_t md;

  vrna_md_set_default(&md);
  tweak(&md);

  return vrna_fold_compound(seq, &md, VRNA_OPTION_DEFAULT);
}


static vrna_fold_compound_t *
fc_constrained(const char   *seq,
               const char   *constraint,
               unsigned int options)
{
  vrna_fold_compound_t *fc = vrna_fold_compound(seq, NULL, VRNA_OPTION_DEFAULT);

  if (constraint)
    vrna_constraints_add(fc, constraint, options);

  return fc;
}


static int
declines(vrna_fold_compound_t *fc)
{
  const char *reason = NULL;

  /* a refusal always comes with a reason */
  return (vrna_cuda_engine_supports(fc, &reason) == 0) && (reason != NULL);
}



/*
 *  Fold bat[] as one batch and compare with ref[] folded one by one. The
 *  reported energy must also be that of the reported structure.
 */
static void
batch_equals_reference(vrna_fold_compound_t **ref,
                       vrna_fold_compound_t **bat,
                       size_t               n,
                       int                  accelerated)
{
  char          **s_ref = (char **)vrna_alloc(sizeof(char *) * n);
  char          **s_bat = (char **)vrna_alloc(sizeof(char *) * n);
  float         *e_ref  = (float *)vrna_alloc(sizeof(float) * n);
  float         *e_bat  = (float *)vrna_alloc(sizeof(float) * n);
  size_t        k;

  for (k = 0; k < n; k++) {
    s_ref[k]  = (char *)vrna_alloc(sizeof(char) * (ref[k]->length + 1));
    s_bat[k]  = (char *)vrna_alloc(sizeof(char) * (bat[k]->length + 1));
    e_ref[k]  = vrna_mfe(ref[k], s_ref[k]);
  }

  for (k = 0; k < n; k++)
    e_bat[k] = UNTOUCHED;

  if (vrna_cuda_devices() == 0)
    accelerated = 0;

  if (accelerated) {
    ck_assert(vrna_mfe_cuda(bat, n, s_bat, e_bat) != 0);
  } else {
    /* a declined batch leaves the output untouched and is left to vrna_mfe() */
    ck_assert(vrna_mfe_cuda(bat, n, s_bat, e_bat) == 0);

    for (k = 0; k < n; k++) {
      ck_assert(s_bat[k][0] == '\0');
      ck_assert(e_bat[k] == UNTOUCHED);
      e_bat[k] = vrna_mfe(bat[k], s_bat[k]);
    }
  }

  for (k = 0; k < n; k++) {
    ck_assert_str_eq(s_ref[k], s_bat[k]);
    ck_assert(fabs(e_ref[k] - e_bat[k]) < 0.001);
    ck_assert(fabs(e_bat[k] - vrna_eval_structure(bat[k], s_bat[k])) < 0.01);
    free(s_ref[k]);
    free(s_bat[k]);
  }

  free(s_ref);
  free(s_bat);
  free(e_ref);
  free(e_bat);
}


static void
model_equals_reference(void (*tweak)(vrna_md_t *),
                       int  accelerated)
{
  vrna_fold_compound_t  *ref[CUDA_N], *bat[CUDA_N];
  size_t                k;

  for (k = 0; k < CUDA_N; k++) {
    ref[k]  = fc_with(cuda_seqs[k], tweak);
    bat[k]  = fc_with(cuda_seqs[k], tweak);
  }

  batch_equals_reference(ref, bat, CUDA_N, accelerated);

  for (k = 0; k < CUDA_N; k++) {
    vrna_fold_compound_free(ref[k]);
    vrna_fold_compound_free(bat[k]);
  }
}


#suite  MFE_CUDA

#tcase  Routing

#test test_supports_accepted_models
{
  void    (*tweaks[])(vrna_md_t *) = {
    md_default, md_dangles0, md_noguclose, md_uniqml, md_span, md_warm, md_nogu, md_notetra,
    md_nsp
  };
  size_t  i;

  for (i = 0; i < sizeof(tweaks) / sizeof(tweaks[0]); i++) {
    vrna_fold_compound_t  *fc     = fc_with(cuda_seqs[0], tweaks[i]);
    const char            *reason = "not set";

    ck_assert(vrna_cuda_engine_supports(fc, &reason) == 1);
    ck_assert(reason == NULL);
    vrna_fold_compound_free(fc);
  }
}

#test test_supports_refuses_models
{
  void    (*tweaks[])(vrna_md_t *) = {
    md_gquad, md_circ, md_dangles1, md_dangles3, md_salt, md_nolp, md_turn
  };
  size_t  i;

  for (i = 0; i < sizeof(tweaks) / sizeof(tweaks[0]); i++) {
    vrna_fold_compound_t *fc = fc_with(cuda_seqs[0], tweaks[i]);

    ck_assert(declines(fc));
    vrna_fold_compound_free(fc);
  }

  ck_assert(vrna_cuda_engine_supports(NULL, NULL) == 0);
}

#test test_supports_refuses_soft_constraints
{
  vrna_fold_compound_t *fc = fc_with(cuda_seqs[0], md_default);

  vrna_sc_init(fc);
  ck_assert(declines(fc));

  vrna_fold_compound_free(fc);
}

#test test_supports_refuses_sliding_window
{
  vrna_md_t             md;
  vrna_fold_compound_t  *fc;

  vrna_md_set_default(&md);
  md.window_size  = 30;
  md.max_bp_span  = 30;

  fc = vrna_fold_compound(cuda_seqs[0], &md, VRNA_OPTION_WINDOW);
  ck_assert(declines(fc));

  vrna_fold_compound_free(fc);
}

#test test_declined_batch_is_untouched
{
  model_equals_reference(md_dangles1, 0);
  model_equals_reference(md_circ, 0);
  model_equals_reference(md_gquad, 0);
  model_equals_reference(md_salt, 0);
  model_equals_reference(md_nolp, 0);
}

#test test_mixed_batch_is_declined
{
  /* the device holds one parameter set and one model per batch */
  void                  (*other[])(vrna_md_t *) = { md_warm, md_dangles0, md_noguclose };
  vrna_fold_compound_t  *ref[CUDA_N], *bat[CUDA_N];
  size_t                k, m;

  for (m = 0; m < sizeof(other) / sizeof(other[0]); m++) {
    for (k = 0; k < CUDA_N; k++) {
      ref[k]  = fc_with(cuda_seqs[k], (k == CUDA_N - 1) ? other[m] : md_default);
      bat[k]  = fc_with(cuda_seqs[k], (k == CUDA_N - 1) ? other[m] : md_default);
    }

    batch_equals_reference(ref, bat, CUDA_N, 0);

    for (k = 0; k < CUDA_N; k++) {
      vrna_fold_compound_free(ref[k]);
      vrna_fold_compound_free(bat[k]);
    }
  }
}

#tcase  Recursion

#test test_batch_default_model
{
  model_equals_reference(md_default, 1);
}

#test test_batch_in_several_chunks
{
  /* a device memory budget this small leaves room for one fold compound per chunk */
  ck_assert(vrna_budget_vram_set("1") != 0);
  model_equals_reference(md_default, 1);
  ck_assert(vrna_budget_vram_set(NULL) != 0);
}

#test test_batch_dangles0
{
  model_equals_reference(md_dangles0, 1);
}

#test test_batch_noGUclosure
{
  model_equals_reference(md_noguclose, 1);
}

#test test_batch_max_bp_span
{
  model_equals_reference(md_span, 1);
}

#test test_batch_temperature
{
  model_equals_reference(md_warm, 1);
}

#test test_batch_noGU
{
  model_equals_reference(md_nogu, 1);
}

#test test_batch_no_special_hairpins
{
  model_equals_reference(md_notetra, 1);
}

#test test_batch_nonstandard_pairs
{
  model_equals_reference(md_nsp, 1);
}

#test test_batch_uniq_ML_fills_fM1
{
  /* the MFE recursion does not read fM1, so compare the matrix itself */
  vrna_fold_compound_t  *ref[CUDA_N], *bat[CUDA_N];
  size_t                k;
  unsigned int          i, j, n;

  for (k = 0; k < CUDA_N; k++) {
    ref[k]  = fc_with(cuda_seqs[k], md_uniqml);
    bat[k]  = fc_with(cuda_seqs[k], md_uniqml);
  }

  batch_equals_reference(ref, bat, CUDA_N, 1);

  for (k = 0; k < CUDA_N; k++) {
    n = bat[k]->length;
    ck_assert(ref[k]->matrices->fM1 != NULL);
    ck_assert(bat[k]->matrices->fM1 != NULL);

    for (j = 1; j <= n; j++)
      for (i = 1; i <= j; i++)
        ck_assert_int_eq(ref[k]->matrices->fM1[bat[k]->jindx[j] + i],
                         bat[k]->matrices->fM1[bat[k]->jindx[j] + i]);

    vrna_fold_compound_free(ref[k]);
    vrna_fold_compound_free(bat[k]);
  }
}

#tcase  Constraints

#test test_hard_constraints_are_declined
{
  /* pairs of the unconstrained MFE structure are restricted to enclose internal loops */
  vrna_fold_compound_t  *ref[HC_N], *bat[HC_N], *fc;
  char                  *s_free;
  short                 *pt;
  size_t                k;
  unsigned int          i, n;

  for (k = 0; k < HC_N; k++) {
    n       = (unsigned int)strlen(hc_seqs[k]);
    s_free  = (char *)vrna_alloc(sizeof(char) * (n + 1));

    fc = fc_constrained(hc_seqs[k], NULL, 0);
    (void)vrna_mfe(fc, s_free);
    vrna_fold_compound_free(fc);

    pt      = vrna_ptable(s_free);
    ref[k]  = fc_constrained(hc_seqs[k], NULL, 0);
    bat[k]  = fc_constrained(hc_seqs[k], NULL, 0);

    for (i = 1; i <= n; i++)
      if ((unsigned int)pt[i] > i) {
        vrna_hc_add_bp(ref[k], i, pt[i], VRNA_CONSTRAINT_CONTEXT_INT_LOOP);
        vrna_hc_add_bp(bat[k], i, pt[i], VRNA_CONSTRAINT_CONTEXT_INT_LOOP);
      }

    free(pt);
    free(s_free);
  }

  batch_equals_reference(ref, bat, HC_N, 0);

  for (k = 0; k < HC_N; k++) {
    vrna_fold_compound_free(ref[k]);
    vrna_fold_compound_free(bat[k]);
  }
}

#main-pre
    srunner_set_tap(sr, "-");
