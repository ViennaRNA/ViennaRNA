#include <stdlib.h>

#include "ViennaRNA/fold_compound.h"
#include "ViennaRNA/utils/basic.h"
#include "ViennaRNA/static/energy_parameter_sets.h"
#include "ViennaRNA/constraints/soft_special.h"

/*
 #################################
 # BEGIN OF FUNCTION DEFINITIONS #
 #################################
 */
PUBLIC int
vrna_sc_mod_m6A(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_m6A,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_pseudouridine(vrna_fold_compound_t  *fc,
                          const unsigned int    *modification_sites,
                          unsigned int            options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_pseudouridine,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_inosine(vrna_fold_compound_t  *fc,
                    const unsigned int    *modification_sites,
                    unsigned int          options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_inosine,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_7DA(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_7DA,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_purine(vrna_fold_compound_t *fc,
                   const unsigned int   *modification_sites,
                   unsigned int         options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_purine,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_dihydrouridine(vrna_fold_compound_t *fc,
                           const unsigned int   *modification_sites,
                           unsigned int         options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_dihydrouridine,
                          modification_sites,
                          options);
}

PUBLIC int
vrna_sc_mod_isoguanosine(vrna_fold_compound_t  *fc,
                         const unsigned int    *modification_sites,
                         unsigned int          options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_isoguanosine,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_isocytidine(vrna_fold_compound_t  *fc,
                        const unsigned int    *modification_sites,
                        unsigned int          options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_isocytidine,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_2AP(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_2AP,
                          modification_sites,
                          options);
}


PUBLIC int
vrna_sc_mod_DAP(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options)
{
  return vrna_sc_mod_json(fc,
                          (const char *)parameter_set_rna_mod_DAP,
                          modification_sites,
                          options);
}

