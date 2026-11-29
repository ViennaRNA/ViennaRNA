#ifndef VIENNA_RNA_PACKAGE_CONSTRAINTS_SOFT_SPECIAL_H
#define VIENNA_RNA_PACKAGE_CONSTRAINTS_SOFT_SPECIAL_H

/**
 *  @file     constraints/soft_special.h
 *  @ingroup  soft_constraints, modified_bases
 *  @brief    Specialized implementations that utilize the soft constraint callback mechanism
 */


/**
 *  @addtogroup modified_bases
 *  @{
 */

/**
 *  @brief Modified base parameter data structure
 *
 *  @see  vrna_sc_mod_read_from_jsonfile(), vrna_sc_mod_read_from_json(),
 *        vrna_sc_mod()
 */
typedef struct vrna_sc_mod_param_s *vrna_sc_mod_param_t;


/**
 *  @brief  Check for sequence positions whether they resemble the fallback base
 *
 *  This flag can be used to enable a sanity check within the vrna_sc_mod*() functions
 *  to see whether a supposedly modified position actually resembles the fallback
 *  base as specified in the modification parameters
 *
 *  @see  vrna_sc_mod_json(), vrna_sc_mod_jsonfile(), vrna_sc_mod(), vrna_sc_mod_m6A(),
 *        vrna_sc_mod_pseudouridine(), vrna_sc_mod_inosine(), vrna_sc_mod_7DA(),
 *        vrna_sc_mod_purine(), vrna_sc_mod_dihydrouridine(),
 *        #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_DEFAULT
 */
#define VRNA_SC_MOD_CHECK_FALLBACK  1


/**
 *  @brief  Check for sequence positions whether they resemble the unmodified base
 *
 *  This flag can be used to enable a sanity check within the vrna_sc_mod*() functions
 *  to see whether a supposedly modified position actually resembles the unmodified
 *  base as specified in the modification parameters
 *
 *  @see  vrna_sc_mod_json(), vrna_sc_mod_jsonfile(), vrna_sc_mod(), vrna_sc_mod_m6A(),
 *        vrna_sc_mod_pseudouridine(), vrna_sc_mod_inosine(), vrna_sc_mod_7DA(),
 *        vrna_sc_mod_purine(), vrna_sc_mod_dihydrouridine(),
 *        #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_DEFAULT
 */
#define VRNA_SC_MOD_CHECK_UNMOD     2

/**
 *  @brief Do not produce any warnings within the vrna_sc_mod*() functions
 *
 *  @see  vrna_sc_mod_json(), vrna_sc_mod_jsonfile(), vrna_sc_mod(), vrna_sc_mod_m6A(),
 *        vrna_sc_mod_pseudouridine(), vrna_sc_mod_inosine(), vrna_sc_mod_7DA(),
 *        vrna_sc_mod_purine(), vrna_sc_mod_dihydrouridine()
 */
#define VRNA_SC_MOD_SILENT          4


/**
 *  @brief  Default settings for the vrna_sc_mod*() functions
 *
 *  @see  vrna_sc_mod_json(), vrna_sc_mod_jsonfile(), vrna_sc_mod(), vrna_sc_mod_m6A(),
 *        vrna_sc_mod_pseudouridine(), vrna_sc_mod_inosine(), vrna_sc_mod_7DA(),
 *        vrna_sc_mod_purine(), vrna_sc_mod_dihydrouridine(),
 *        #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT
 */
#define VRNA_SC_MOD_DEFAULT         (VRNA_SC_MOD_CHECK_FALLBACK | VRNA_SC_MOD_CHECK_UNMOD)

/**
 *  @brief Parse and extract energy parameters for a modified base from a JSON file
 *
 *  @see  vrna_sc_mod_read_from_json(), vrna_sc_mod_parameters_free(), vrna_sc_mod(),
 *        @rstinline :ref:`usage-io-params-modified-bases` @endrst
 *
 *  @param  filename    The JSON file containing the specifications of the modified base
 *  @param  md          A model-details data structure (for look-up of canonical base pairs)
 *  @return             Parameters of the modified base
 */
vrna_sc_mod_param_t
vrna_sc_mod_read_from_jsonfile(const char *filename,
                               vrna_md_t  *md);


/**
 *  @brief Parse and extract energy parameters for a modified base from a JSON string
 *
 *  @see  vrna_sc_mod_read_from_jsonfile(), vrna_sc_mod_parameters_free(), vrna_sc_mod(),
 *        @rstinline :ref:`usage-io-params-modified-bases` @endrst
 *
 *  @param  json    The JSON string containing the specifications of the modified base
 *  @param  md      A model-details data structure (for look-up of canonical base pairs)
 *  @return         Parameters of the modified base
 */
vrna_sc_mod_param_t
vrna_sc_mod_read_from_json(const char *json,
                           vrna_md_t  *md);


/**
 *  @brief Release memory occupied by a modified base parameter data structure
 *
 *  Properly free a #vrna_sc_mod_param_t data structure
 *
 *  @param  params  The data structure to free
 */
void
vrna_sc_mod_parameters_free(vrna_sc_mod_param_t params);


/**
 *  @brief  Prepare soft constraint callbacks for modified base as specified in JSON string
 *
 *  This function prepares all requirements to acknowledge modified bases as specified
 *  in the provided @p json string. All subsequent predictions will treat each
 *  modification site special and adjust energy contributions if necessary.
 *
 *  @see  vrna_sc_mod_jsonfile(), vrna_sc_mod(), vrna_sc_mod_m6A(),
 *        vrna_sc_mod_pseudouridine(), vrna_sc_mod_inosine(),
 *        vrna_sc_mod_7DA(), vrna_sc_mod_purine(), vrna_sc_mod_dihydrouridine(),
 *        #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT,
 *        @rstinline :ref:`usage-io-params-modified-bases` @endrst
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  json                The JSON formatted string with the modified base parameters
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_json(vrna_fold_compound_t *fc,
                 const char           *json,
                 const unsigned int   *modification_sites,
                 unsigned int         options);


/**
 *  @brief  Prepare soft constraint callbacks for modified base as specified in JSON string
 *
 *  Similar to vrna_sc_mod_json(), this function prepares all requirements to
 *  acknowledge modified bases as specified in the provided @p json file.
 *  All subsequent predictions will treat each
 *  modification site special and adjust energy contributions if necessary.
 *
 *  @see  vrna_sc_mod_json(), vrna_sc_mod(), vrna_sc_mod_m6A(),
 *        vrna_sc_mod_pseudouridine(), vrna_sc_mod_inosine(),
 *        vrna_sc_mod_7DA(), vrna_sc_mod_purine(), vrna_sc_mod_dihydrouridine(),
 *        #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT,
 *        @rstinline :ref:`usage-io-params-modified-bases` @endrst
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  json_file           The JSON formatted string with the modified base parameters
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_jsonfile(vrna_fold_compound_t *fc,
                     const char           *json_file,
                     const unsigned int   *modification_sites,
                     unsigned int         options);


/**
 *  @brief  Prepare soft constraint callbacks for modified base as specified in JSON string
 *
 *  This function takes a #vrna_sc_mod_param_t data structure as obtained
 *  from vrna_sc_mod_read_from_json() or vrna_sc_mod_read_from_jsonfile()
 *  and prepares all requirements to acknowledge modified bases as specified
 *  in the provided @p params data structure.
 *  All subsequent predictions will treat each
 *  modification site special and adjust energy contributions if necessary.
 *
 *  @see  vrna_sc_mod_read_from_json(), vrna_sc_mod_read_from_jsonfile(),
 *        vrna_sc_mod_json(), vrna_sc_mod_jsonfile(), vrna_sc_mod_m6A(),
 *        vrna_sc_mod_pseudouridine(), vrna_sc_mod_inosine(),
 *        vrna_sc_mod_7DA(), vrna_sc_mod_purine(), vrna_sc_mod_dihydrouridine()
 *        #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  params              The modified base parameters
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod(vrna_fold_compound_t      *fc,
            const vrna_sc_mod_param_t params,
            const unsigned int        *modification_sites,
            unsigned int              options);


/**
 *  @brief  Add soft constraint callbacks for N6-methyl-adenosine (m6A)
 *
 *  This is a convenience wrapper to add support for m6A using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from @rstinline :cite:t:`kierzek:2022` @endrst.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_m6A(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options);


/**
 *  @brief  Add soft constraint callbacks for Pseudouridine
 *
 *  This is a convenience wrapper to add support for pseudouridine using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from @rstinline :cite:t:`hudson:2013` @endrst.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_pseudouridine(vrna_fold_compound_t  *fc,
                          const unsigned int    *modification_sites,
                          unsigned int          options);


/**
 *  @brief  Add soft constraint callbacks for Inosine
 *
 *  This is a convenience wrapper to add support for inosine using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from @rstinline :cite:t:`wright:2007` @endrst and @rstinline :cite:t:`wright:2018` @endrst.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_inosine(vrna_fold_compound_t  *fc,
                    const unsigned int    *modification_sites,
                    unsigned int          options);


/**
 *  @brief  Add soft constraint callbacks for 7-deaza-adenosine (7DA)
 *
 *  This is a convenience wrapper to add support for 7-deaza-adenosine using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from @rstinline :cite:t:`richardson:2016` @endrst.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_7DA(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options);


/**
 *  @brief  Add soft constraint callbacks for Purine (a.k.a. nebularine)
 *
 *  This is a convenience wrapper to add support for Purine using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from @rstinline :cite:t:`jolley:2017` @endrst.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_purine(vrna_fold_compound_t *fc,
                   const unsigned int   *modification_sites,
                   unsigned int         options);


/**
 *  @brief  Add soft constraint callbacks for dihydrouridine
 *
 *  This is a convenience wrapper to add support for dihydrouridine using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from Rosetta/RECESS predictions.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_dihydrouridine(vrna_fold_compound_t *fc,
                           const unsigned int   *modification_sites,
                           unsigned int         options);


/**
 *  @brief  Add soft constraint callbacks for isoguanosine (iG)
 *
 *  This is a convenience wrapper to add support for isoguanosine using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from @rstinline :cite:t:`doi:10.1073/pnas.1523335113` @endrst.
 *
 *  Isoguanosine uses the one-letter code @p B and its only pairing partner is
 *  isocytidine, which uses the one-letter code @p S. Since the energy
 *  parameters of the two bases refer to each other, the isocytidine
 *  parameters should be added as well, e.g. through
 *  vrna_sc_mod_isocytidine(), to obtain the full set of corrections for
 *  duplexes that contain the modified base pair.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT, vrna_sc_mod_isocytidine()
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_isoguanosine(vrna_fold_compound_t  *fc,
                         const unsigned int    *modification_sites,
                         unsigned int          options);


/**
 *  @brief  Add soft constraint callbacks for isocytidine (iC)
 *
 *  This is a convenience wrapper to add support for isocytidine using the
 *  soft constraint callback mechanism. Modification sites are provided
 *  as a list of sequence positions (1-based). Energy parameter corrections
 *  are derived from @rstinline :cite:t:`doi:10.1073/pnas.1523335113` @endrst.
 *
 *  Isocytidine uses the one-letter code @p S and its only pairing partner is
 *  isoguanosine, which uses the one-letter code @p B. Since the energy
 *  parameters of the two bases refer to each other, the isoguanosine
 *  parameters should be added as well, e.g. through
 *  vrna_sc_mod_isoguanosine(), to obtain the full set of corrections for
 *  duplexes that contain the modified base pair.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT, vrna_sc_mod_isoguanosine()
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_isocytidine(vrna_fold_compound_t  *fc,
                        const unsigned int    *modification_sites,
                        unsigned int          options);


/**
 *  @brief  Add soft constraint callbacks for 2-aminopurine riboside (2AP)
 *
 *  This is a convenience wrapper to add support for 2-aminopurine riboside
 *  using the soft constraint callback mechanism. Modification sites are
 *  provided as a list of sequence positions (1-based). Energy parameter
 *  corrections are derived from @rstinline :cite:t:`doi:10.1093/nar/gkaa654` @endrst.
 *
 *  2-aminopurine riboside uses the one-letter code @p 2 and pairs with
 *  uridine only.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT, vrna_sc_mod_DAP()
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_2AP(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options);


/**
 *  @brief  Add soft constraint callbacks for 2,6-diaminopurine riboside (DAP)
 *
 *  This is a convenience wrapper to add support for 2,6-diaminopurine
 *  riboside using the soft constraint callback mechanism. Modification sites
 *  are provided as a list of sequence positions (1-based). Energy parameter
 *  corrections are derived from @rstinline :cite:t:`doi:10.1093/nar/gkaa654` @endrst.
 *
 *  2,6-diaminopurine riboside uses the one-letter code @p 4 and pairs with
 *  uridine only. The letter @p D is already taken by dihydrouridine.
 *
 *  @see  #VRNA_SC_MOD_CHECK_FALLBACK, #VRNA_SC_MOD_CHECK_UNMOD, #VRNA_SC_MOD_SILENT,
 *        #VRNA_SC_MOD_DEFAULT, vrna_sc_mod_2AP()
 *
 *  @param  fc                  The fold_compound the corrections should be bound to
 *  @param  modification_sites  A list of modification site, i.e. positions that contain the modified base (1-based, last element in the list indicated by 0)
 *  @param  options             A bitvector of options how to handle the input, e.g. #VRNA_SC_MOD_DEFAULT
 *  @return Number of sequence positions modified base parameters will be used for
 */
int
vrna_sc_mod_DAP(vrna_fold_compound_t  *fc,
                const unsigned int    *modification_sites,
                unsigned int          options);


/**
 * @}
 */
#endif
