#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <ViennaRNA/data_structures.h>
#include <ViennaRNA/model.h>
#include <ViennaRNA/fold_compound.h>
#include <ViennaRNA/eval.h>
#include <ViennaRNA/constraints/soft_special.h>
#include <ViennaRNA/constraints/sc_cb_intern.h>

#suite ModifiedBases

#tcase  CrossReferencedParameters

#test test_mod_base_cross_reference
{
  /*
   *  Two parameter files that define a pair of modified bases, each of which
   *  refers to the other one.  The duplex
   *
   *    5' G C iG G 3'
   *    3' C G iC C 5'
   *
   *  contains the stack 5'C iG3' / 3'G iC5' whose energy is declared in the
   *  iG file as the key CXGY.
   */
  const char *json_ig = "{ \"modified_base\": { \"unmodified\": \"G\", \"fallback\": \"G\","
                         " \"one_letter_code\": \"X\", \"pairing_partners\": [\"Y\"],"
                         " \"stacking_energies\": { \"CXGY\": -2.46 } } }";
  const char *json_ig_alt = "{ \"modified_base\": { \"unmodified\": \"G\", \"fallback\": \"G\","
                             " \"one_letter_code\": \"X\", \"pairing_partners\": [\"Y\"],"
                             " \"stacking_energies\": { \"CXGY\": -1.46 } } }";
  const char *json_ic = "{ \"modified_base\": { \"unmodified\": \"C\", \"fallback\": \"C\","
                         " \"one_letter_code\": \"Y\", \"pairing_partners\": [\"X\"],"
                         " \"stacking_energies\": { \"YXXY\": -2.45 } } }";

  vrna_md_t             md_ref, md_ab, md_ba;
  vrna_sc_mod_param_t   ig_a, ic_a, ig_alt, ic_ba, ig_ba;
  vrna_fold_compound_t  *fc;
  unsigned int          sites[2], i;
  char                  structure[9];
  double                e_ref, e_ab, e_ba, e_alt;

  for (i = 0; i < 4; i++)
    structure[i] = '(';
  for (i = 4; i < 8; i++)
    structure[i] = ')';
  structure[8] = '\0';

  /* reference: the very same duplex without any modification */
  vrna_md_set_default(&md_ref);
  fc      = vrna_fold_compound("GCGG&CCGC", &md_ref, VRNA_OPTION_DEFAULT);
  e_ref   = vrna_eval_structure(fc, structure);
  vrna_fold_compound_free(fc);

  /* iG file first, then the iC file that it refers to */
  vrna_md_set_default(&md_ab);
  ig_a  = vrna_sc_mod_read_from_json(json_ig, &md_ab);
  ic_a  = vrna_sc_mod_read_from_json(json_ic, &md_ab);

  ck_assert_ptr_nonnull(ig_a);
  ck_assert_ptr_nonnull(ic_a);
  ck_assert_int_gt((int)ig_a->encoding, 5);
  ck_assert_int_gt((int)ic_a->encoding, 5);
  ck_assert_int_ne((int)ig_a->encoding, (int)ic_a->encoding);
  ck_assert_int_gt((int)ig_a->ptypes[ic_a->encoding][ig_a->encoding], 0);
  ck_assert_int_eq(md_ab.n_mod_bases, 2);

  fc        = vrna_fold_compound("GCGG&CCGC", &md_ab, VRNA_OPTION_DEFAULT);
  sites[0]  = 3;
  sites[1]  = 0;
  vrna_sc_mod(fc, ig_a, sites, VRNA_SC_MOD_DEFAULT);
  sites[0]  = 6;
  sites[1]  = 0;
  vrna_sc_mod(fc, ic_a, sites, VRNA_SC_MOD_DEFAULT);
  e_ab      = vrna_eval_structure(fc, structure);
  vrna_fold_compound_free(fc);

  /* the declared stack must actually be used */
  ck_assert(fabs(e_ab - e_ref) > 1e-6);

  /* same files, loaded in the opposite order */
  vrna_md_set_default(&md_ba);
  ic_ba = vrna_sc_mod_read_from_json(json_ic, &md_ba);
  ig_ba = vrna_sc_mod_read_from_json(json_ig, &md_ba);

  ck_assert_ptr_nonnull(ic_ba);
  ck_assert_ptr_nonnull(ig_ba);
  ck_assert_int_ne((int)ig_ba->encoding, (int)ig_a->encoding);
  ck_assert_int_eq((int)ic_ba->encoding, (int)ig_a->encoding);

  fc        = vrna_fold_compound("GCGG&CCGC", &md_ba, VRNA_OPTION_DEFAULT);
  sites[0]  = 3;
  sites[1]  = 0;
  vrna_sc_mod(fc, ig_ba, sites, VRNA_SC_MOD_DEFAULT);
  sites[0]  = 6;
  sites[1]  = 0;
  vrna_sc_mod(fc, ic_ba, sites, VRNA_SC_MOD_DEFAULT);
  e_ba      = vrna_eval_structure(fc, structure);
  vrna_fold_compound_free(fc);

  ck_assert(fabs(e_ba - e_ab) < 1e-6);

  /* raise the declared stack energy by exactly 1.00 kcal/mol */
  vrna_md_set_default(&md_ref);
  ig_alt  = vrna_sc_mod_read_from_json(json_ig_alt, &md_ref);
  ic_a    = vrna_sc_mod_read_from_json(json_ic, &md_ref);
  ck_assert_ptr_nonnull(ig_alt);

  fc        = vrna_fold_compound("GCGG&CCGC", &md_ref, VRNA_OPTION_DEFAULT);
  sites[0]  = 3;
  sites[1]  = 0;
  vrna_sc_mod(fc, ig_alt, sites, VRNA_SC_MOD_DEFAULT);
  sites[0]  = 6;
  sites[1]  = 0;
  vrna_sc_mod(fc, ic_a, sites, VRNA_SC_MOD_DEFAULT);
  e_alt     = vrna_eval_structure(fc, structure);
  vrna_fold_compound_free(fc);

  ck_assert(fabs((e_alt - e_ab) - 1.00) < 1e-6);
}

#test test_shipped_isoguanosine_and_isocytidine_parameters
{
  /*
   *  The isoguanosine and isocytidine parameter files that ship with the
   *  package refer to each other, so they must be loaded into the same
   *  model details object and the resulting pair type must be usable.
   */
  const char            *dir;
  char                  file_ig[1024], file_ic[1024];
  vrna_md_t             md;
  vrna_sc_mod_param_t   ig, ic;
  vrna_fold_compound_t  *fc;
  unsigned int          sites[2], i;
  char                  structure[9];
  double                e_ref, e_mod;
  FILE                  *fp;

  dir = getenv("MISC_DIR");
  if (dir == NULL)
    dir = "../misc";

  snprintf(file_ig, sizeof(file_ig), "%s/rna_mod_isoguanosine_parameters.json", dir);
  snprintf(file_ic, sizeof(file_ic), "%s/rna_mod_isocytidine_parameters.json", dir);

  fp = fopen(file_ig, "r");
  ck_assert_msg(fp != NULL, "cannot open %s", file_ig);
  fclose(fp);

  fp = fopen(file_ic, "r");
  ck_assert_msg(fp != NULL, "cannot open %s", file_ic);
  fclose(fp);

  vrna_md_set_default(&md);
  ig  = vrna_sc_mod_read_from_jsonfile(file_ig, &md);
  ic  = vrna_sc_mod_read_from_jsonfile(file_ic, &md);

  ck_assert_ptr_nonnull(ig);
  ck_assert_ptr_nonnull(ic);
  ck_assert_int_eq(md.n_mod_bases, 2);
  ck_assert_int_eq(md.mod_letters[ig->encoding - 6], 'B');
  ck_assert_int_eq(md.mod_letters[ic->encoding - 6], 'S');
  ck_assert_int_eq(ig->nt[ig->encoding], 'B');
  ck_assert_int_eq(ic->nt[ic->encoding], 'S');
  /*
   *  nt_ref keeps the encoding of the unmodified reference base, C = 2, G = 3.
   *  The iG set was read before the iC file, hence it cannot know the reference
   *  base of S yet, while the iC set knows both.
   */
  ck_assert_int_eq(ic->nt_ref[ic->encoding], 2);
  ck_assert_int_eq(ic->nt_ref[ig->encoding], 3);
  ck_assert_int_eq(ig->nt_ref[ic->encoding], 0);
  ck_assert_int_gt((int)ig->ptypes[ic->encoding][ig->encoding], 0);
  ck_assert_int_gt((int)ic->ptypes[ig->encoding][ic->encoding], 0);

  for (i = 0; i < 4; i++)
    structure[i] = '(';
  for (i = 4; i < 8; i++)
    structure[i] = ')';
  structure[8] = '\0';

  fc      = vrna_fold_compound("GCGG&CCGC", &md, VRNA_OPTION_DEFAULT);
  e_ref   = vrna_eval_structure(fc, structure);

  sites[0]  = 3;
  sites[1]  = 0;
  vrna_sc_mod(fc, ig, sites, VRNA_SC_MOD_DEFAULT);
  sites[0]  = 6;
  sites[1]  = 0;
  vrna_sc_mod(fc, ic, sites, VRNA_SC_MOD_DEFAULT);
  e_mod     = vrna_eval_structure(fc, structure);
  vrna_fold_compound_free(fc);

  /* the iG:iC stack must contribute a correction of its own */
  ck_assert(fabs(e_mod - e_ref) > 1e-6);
}

#test test_shipped_aminopurine_parameters
{
  /*
   *  The 2-aminopurine and 2,6-diaminopurine parameter files describe bases
   *  that replace adenine and pair with uridine.  Both must be usable from the
   *  same registry and must correct the stack
   *
   *    5' C 2AP 3'
   *    3' G  U  5'
   */
  const char            *dir;
  char                  file_2ap[1024], file_dap[1024];
  vrna_md_t             md;
  vrna_sc_mod_param_t   ap, dap;
  vrna_fold_compound_t  *fc;
  unsigned int          sites[2], i;
  char                  structure[9];
  double                e_ref, e_ap, e_dap;
  FILE                  *fp;

  dir = getenv("MISC_DIR");
  if (dir == NULL)
    dir = "../misc";

  snprintf(file_2ap, sizeof(file_2ap), "%s/rna_mod_2AP_parameters.json", dir);
  snprintf(file_dap, sizeof(file_dap), "%s/rna_mod_DAP_parameters.json", dir);

  fp = fopen(file_2ap, "r");
  ck_assert_msg(fp != NULL, "cannot open %s", file_2ap);
  fclose(fp);

  fp = fopen(file_dap, "r");
  ck_assert_msg(fp != NULL, "cannot open %s", file_dap);
  fclose(fp);

  vrna_md_set_default(&md);
  ap  = vrna_sc_mod_read_from_jsonfile(file_2ap, &md);
  dap = vrna_sc_mod_read_from_jsonfile(file_dap, &md);

  ck_assert_ptr_nonnull(ap);
  ck_assert_ptr_nonnull(dap);
  ck_assert_int_eq(ap->one_letter_code, '2');
  ck_assert_int_eq(dap->one_letter_code, '4');
  ck_assert_int_ne((int)ap->encoding, (int)dap->encoding);
  ck_assert_int_eq(md.n_mod_bases, 2);

  for (i = 0; i < 4; i++)
    structure[i] = '(';
  for (i = 4; i < 8; i++)
    structure[i] = ')';
  structure[8] = '\0';

  fc    = vrna_fold_compound("GCAG&CUGC", &md, VRNA_OPTION_DEFAULT);
  e_ref = vrna_eval_structure(fc, structure);

  sites[0] = 3;
  sites[1] = 0;
  vrna_sc_mod(fc, ap, sites, VRNA_SC_MOD_DEFAULT);
  e_ap = vrna_eval_structure(fc, structure);
  vrna_fold_compound_free(fc);

  fc    = vrna_fold_compound("GCAG&CUGC", &md, VRNA_OPTION_DEFAULT);
  ck_assert_ptr_nonnull(fc);
  e_ref = vrna_eval_structure(fc, structure);
  sites[0] = 3;
  sites[1] = 0;
  vrna_sc_mod(fc, dap, sites, VRNA_SC_MOD_DEFAULT);
  e_dap = vrna_eval_structure(fc, structure);
  vrna_fold_compound_free(fc);

  ck_assert(fabs(e_ap - e_ref) > 1e-6);
  ck_assert(fabs(e_dap - e_ref) > 1e-6);
  ck_assert(fabs(e_dap - e_ap) > 1e-6);
}

#main-pre
{
  srunner_set_tap(sr, "-");
}
