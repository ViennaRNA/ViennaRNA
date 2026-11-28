#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>

#include "json/json.h"

#include "ViennaRNA/utils/basic.h"
#include "ViennaRNA/utils/log.h"
#include "ViennaRNA/fold_compound.h"
#include "ViennaRNA/datastructures/string.h"
#include "ViennaRNA/io/utils.h"
#include "ViennaRNA/constraints/soft_special.h"

#include "ViennaRNA/constraints/sc_cb_intern.h"


#ifndef INLINE
# ifdef __GNUC__
#   define INLINE inline
# else
#   define INLINE
# endif
#endif

/*
 #################################
 # GLOBAL VARIABLES              #
 #################################
 */

/*
 #################################
 # PRIVATE VARIABLES             #
 #################################
 */

/*
 #################################
 # PRIVATE FUNCTION DECLARATIONS #
 #################################
 */

PRIVATE int
mod_base_slot(vrna_md_t *md,
              char      c);


PRIVATE int
encode_letter(const vrna_md_t *md,
              char            c);


PRIVATE int
encode_letter_ref(vrna_md_t *md,
                  char      c,
                  const char *context);


PRIVATE unsigned int
parse_stacks(JsonNode   *dom,
             const char *identifier,
             vrna_md_t  *md,
             size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
             int        (*storage)[MAX_PAIRS][MAX_ALPHABET][MAX_ALPHABET]);


PRIVATE unsigned int
parse_mismatch(JsonNode   *dom,
               const char *identifier,
               vrna_md_t  *md,
               size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
               int        (*storage)[MAX_PAIRS][MAX_ALPHABET][MAX_ALPHABET]);


PRIVATE unsigned int
parse_dangles(JsonNode   *dom,
              const char *identifier,
              vrna_md_t  *md,
              size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
              int        (*storage)[MAX_PAIRS][MAX_ALPHABET]);


PRIVATE unsigned int
parse_terminal(JsonNode   *dom,
               const char *identifier,
               vrna_md_t  *md,
               size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
               int        (*storage)[MAX_PAIRS]);


/*
 #################################
 # BEGIN OF FUNCTION DEFINITIONS #
 #################################
 */
PRIVATE int
mod_base_slot(vrna_md_t *md,
              char      c)
{
  /*
   *  Return the registry slot of the modified base with one-letter code c.
   *  If the letter has not been seen before, a provisional slot is created.
   *  This way, parameter files may refer to modified bases that are only
   *  defined in a file that is read later on.
   */
  int i;

  if (!md)
    return -1;

  for (i = 0; i < (int)md->n_mod_bases; i++)
    if (md->mod_letters[i] == c)
      return i;

  if (md->n_mod_bases >= VRNA_MOD_MAX_BASES)
    return -1;

  i = (int)(md->n_mod_bases++);

  md->mod_letters[i]    = c;
  md->mod_unmodified[i] = 0;
  md->mod_fallback[i]   = 0;

  return i;
}


PRIVATE int
encode_letter(const vrna_md_t *md,
              char            c)
{
  /*
   *  Map a one-letter code to its symbol within the encoding alphabet.
   *  Canonical bases obtain 1..4, registered modified bases 6 + slot,
   *  and unknown letters 0.
   */
  int i;

  switch (c = toupper(c)) {
    case 'A':
      return 1;
    case 'C':
      return 2;
    case 'G':
      return 3;
    case 'U':
    case 'T':
      return 4;
    default:
      break;
  }

  if (md)
    for (i = 0; i < (int)md->n_mod_bases; i++)
      if (md->mod_letters[i] == c)
        return 6 + i;

  return 0;
}


PRIVATE int
encode_letter_ref(vrna_md_t  *md,
                  char       c,
                  const char *context)
{
  /*
   *  Like encode_letter(), but unknown letters are presumed to be modified
   *  bases that are defined by a parameter file yet to be read.  Such
   *  forward references obtain a provisional slot in the registry and
   *  produce a warning (once per letter) that names the parameter table
   *  they appeared in.
   */
  int enc, slot;

  enc = encode_letter(md, c);

  if (enc)
    return enc;

  slot = mod_base_slot(md, toupper(c));

  if (slot < 0) {
    vrna_log_warning("%s contains \"%c\", but the model details already hold "
                     "the maximal number of %d modified bases",
                     context,
                     c,
                     VRNA_MOD_MAX_BASES);
    return 0;
  }

  return 6 + slot;
}


PRIVATE INLINE int
is_modified(unsigned int enc)
{
  return enc > 5;
}


PRIVATE INLINE unsigned int
ref_encoding(const vrna_md_t *md,
             unsigned int    enc)
{
  /*
   *  Symbol to use when the reference (i.e. unmodified) energy contribution
   *  of a sequence position has to be determined.
   */
  if (is_modified(enc) &&
      ((enc - 6) < md->n_mod_bases) &&
      (md->mod_fallback[enc - 6] > 0))
    return md->mod_fallback[enc - 6];

  return is_modified(enc) ? 0 : enc;
}


PRIVATE INLINE unsigned int
ref_pair_type(const vrna_md_t *md,
              unsigned int    a,
              unsigned int    b)
{
  return (unsigned int)md->pair[ref_encoding(md, a)][ref_encoding(md, b)];
}


PRIVATE void
param_ignored(const char *identifier,
              const char *key)
{
  vrna_log_warning("%s: base pair type for \"%s\" is unknown; entry ignored. "
                   "Is the pairing partner listed in pairing_partners?",
                   identifier,
                   key);
}


PUBLIC vrna_sc_mod_param_t
vrna_sc_mod_read_from_jsonfile(const char *filename,
                               vrna_md_t  *md)
{
  char                *ptr;
  FILE                *param_file;
  vrna_sc_mod_param_t params;

  params      = NULL;
  param_file  = fopen(filename, "r");

  if (param_file) {
    vrna_string_t param_content = vrna_string_make("");

    while ((ptr = vrna_read_line(param_file))) {
      param_content = vrna_string_append_cstring(param_content, ptr);
      free(ptr);
    }

    fclose(param_file);

    params = vrna_sc_mod_read_from_json(param_content, md);

    if (!params)
      vrna_log_warning("JSON content could not be read from file \"%s\"",
                           filename);

    vrna_string_free(param_content);
  }

  return params;
}


PUBLIC vrna_sc_mod_param_t
vrna_sc_mod_read_from_json(const char *json,
                           vrna_md_t  *md_p)
{
  vrna_md_t           *md, md_default;
  vrna_sc_mod_param_t parameters = NULL;

  if (json) {
    if (!json_validate(json)) {
      vrna_log_warning("JSON content is not valid\n");
      return NULL;
    }

    JsonNode *dom = json_decode(json);
    if (md_p) {
      md = md_p;
    } else {
      vrna_md_set_default(&md_default);
      md = &md_default;
    }

    if (dom) {
      JsonNode *e, *entry, *mod_data;

      parameters = (struct vrna_sc_mod_param_s *)vrna_alloc(sizeof(struct vrna_sc_mod_param_s));

      parameters->name                = NULL;
      parameters->available           = 0;
      parameters->num_ptypes          = 0;
      parameters->one_letter_code     = '\0';
      parameters->pairing_partners[0] = '\0';
      parameters->unmodified          = '\0';

      mod_data = json_find_member(dom, "modified_base");

      if ((mod_data) &&
          (e = json_find_member(mod_data, "name")) &&
          (e->tag == JSON_STRING))
        parameters->name = strdup(e->string_);

      /* use one-letter code as specified in json file */
      int slot = -1;

      if ((mod_data) &&
          (e = json_find_member(mod_data, "one_letter_code")) &&
          (e->tag == JSON_STRING) &&
          (strlen(e->string_) == 1)) {
        char code = toupper(e->string_[0]);

        if (strchr("ACGUT", code)) {
          vrna_log_warning("one-letter code \"%c\" of modified base conflicts "
                           "with a canonical nucleotide",
                           code);
        } else if ((slot = mod_base_slot(md, code)) < 0) {
          vrna_log_warning("too many modified bases in the model details, "
                           "at most %d can be handled at a time",
                           VRNA_MOD_MAX_BASES);
        } else {
          if (md->mod_unmodified[slot])
            vrna_log_warning("modified base \"%c\" is defined more than once",
                             code);

          parameters->one_letter_code = code;
          parameters->encoding        = (unsigned int)(6 + slot);
        }
      }

      if (!parameters->one_letter_code) {
        vrna_log_warning("modified base specification lacks a valid one-letter code");
        free(parameters);
        json_delete(dom);
        return NULL;
      }

      /* unmodified base */
      if ((mod_data) &&
          (e = json_find_member(mod_data, "unmodified")) &&
          (e->tag == JSON_STRING) &&
          (strlen(e->string_) == 1)) {
        int enc = encode_letter(md, e->string_[0]);

        if ((enc < 1) || (enc > 4)) {
          vrna_log_warning("unmodified base of \"%c\" must be one of A, C, G, or U",
                           parameters->one_letter_code);
        } else {
          parameters->unmodified          = toupper(e->string_[0]);
          parameters->unmodified_encoding = (unsigned int)enc;

          if ((slot >= 0) && (slot < VRNA_MOD_MAX_BASES))
            md->mod_unmodified[slot] = (unsigned char)enc;
        }
      } else {
        vrna_log_warning("modified base \"%c\" lacks an unmodified base",
                         parameters->one_letter_code);
      }

      /* fallback base, defaults to the unmodified base */
      if ((mod_data) &&
          (e = json_find_member(mod_data, "fallback")) &&
          (e->tag == JSON_STRING) &&
          (strlen(e->string_) == 1)) {
        int enc = encode_letter(md, e->string_[0]);

        if ((enc < 1) || (enc > 4)) {
          vrna_log_warning("fallback base of \"%c\" must be one of A, C, G, or U",
                           parameters->one_letter_code);
        } else {
          parameters->fallback          = toupper(e->string_[0]);
          parameters->fallback_encoding = (unsigned int)enc;
        }
      }

      if (!parameters->fallback_encoding) {
        parameters->fallback          = parameters->unmodified;
        parameters->fallback_encoding = parameters->unmodified_encoding;
      }

      if ((slot >= 0) && (slot < VRNA_MOD_MAX_BASES))
        md->mod_fallback[slot] = (unsigned char)(parameters->fallback_encoding);

      size_t cnt = 0;

      if ((mod_data) &&
          (e = json_find_member(mod_data, "pairing_partners")) &&
          (e->tag == JSON_ARRAY)) {
        json_foreach(entry, e) {
          if ((entry->tag == JSON_STRING) &&
              (strlen(entry->string_) == 1) &&
              (cnt < 6)) {
            int enc = encode_letter_ref(md,
                                        entry->string_[0],
                                        "pairing_partners");

            if (enc == 0)
              continue;

            parameters->ptypes[parameters->encoding][enc] = ++(parameters->num_ptypes);
            parameters->ptypes[enc][parameters->encoding] = ++(parameters->num_ptypes);
            parameters->pairing_partners[cnt]             = toupper(entry->string_[0]);
            parameters->pairing_partners_encoding[cnt++]  = (unsigned int)enc;
          }
        }
      }

      parameters->pairing_partners[cnt] = '\0';

      if (parse_stacks(dom, "stacking_energies", md, &(parameters->ptypes),
                       &(parameters->stack_dG)) > 0)
        parameters->available |= MOD_PARAMS_STACK_dG;

      if (parse_stacks(dom, "stacking_enthalpies", md, &(parameters->ptypes),
                       &(parameters->stack_dH)) > 0)
        parameters->available |= MOD_PARAMS_STACK_dH;

      if (parse_mismatch(dom, "mismatch_energies", md, &(parameters->ptypes),
                         &(parameters->mismatch_dG)) > 0)
        parameters->available |= MOD_PARAMS_MISMATCH_dG;

      if (parse_mismatch(dom, "mismatch_enthalpies", md, &(parameters->ptypes),
                         &(parameters->mismatch_dH)) > 0)
        parameters->available |= MOD_PARAMS_MISMATCH_dH;

      if (parse_terminal(dom, "terminal_energies", md, &(parameters->ptypes),
                         &(parameters->terminal_dG)) > 0)
        parameters->available |= MOD_PARAMS_TERMINAL_dG;

      if (parse_terminal(dom, "terminal_enthalpies", md, &(parameters->ptypes),
                         &(parameters->terminal_dH)) > 0)
        parameters->available |= MOD_PARAMS_TERMINAL_dH;

      if (parse_dangles(dom, "dangle5_energies", md, &(parameters->ptypes),
                        &(parameters->dangle5_dG)) > 0)
        parameters->available |= MOD_PARAMS_DANGLES_dG;

      if (parse_dangles(dom, "dangle5_enthalpies", md, &(parameters->ptypes),
                        &(parameters->dangle5_dH)) > 0)
        parameters->available |= MOD_PARAMS_DANGLES_dH;

      if (parse_dangles(dom, "dangle3_energies", md, &(parameters->ptypes),
                        &(parameters->dangle3_dG)) > 0)
        parameters->available |= MOD_PARAMS_DANGLES_dG;

      if (parse_dangles(dom, "dangle3_enthalpies", md, &(parameters->ptypes),
                        &(parameters->dangle3_dH)) > 0)
        parameters->available |= MOD_PARAMS_DANGLES_dH;

      /* remember the alphabet of all symbols this parameter set refers to */
      {
        static const char canonical[] = "_ACGU";
        unsigned int      i;

        for (i = 0; i <= 4; i++) {
          parameters->nt[i]     = canonical[i];
          parameters->nt_ref[i] = (unsigned char)i;
        }

        parameters->nt[5]     = 'T';
        parameters->nt_ref[5] = 5;

        for (i = 0; i < md->n_mod_bases; i++) {
          parameters->nt[6 + i]     = md->mod_letters[i];
          parameters->nt_ref[6 + i] = md->mod_fallback[i];
        }
      }

      json_delete(dom);
    }
  }

  return parameters;
}


PUBLIC void
vrna_sc_mod_parameters_free(vrna_sc_mod_param_t params)
{
  if (params) {
    free(params->name);
    free(params);
  }
}


/*
 #####################################
 # BEGIN OF STATIC HELPER FUNCTIONS  #
 #####################################
 */
PRIVATE unsigned int
parse_stacks(JsonNode   *dom,
             const char *identifier,
             vrna_md_t  *md,
             size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
             int        (*storage)[MAX_PAIRS][MAX_ALPHABET][MAX_ALPHABET])
{
  unsigned char num_params = 0;
  size_t        i;
  unsigned int  enc[5] = {
    0, 0, 0, 0, 0
  };
  JsonNode      *entry, *e, *mod_data;

  /* go through storage and initialize */
  for (size_t i = 0; i < MAX_PAIRS; i++)
    for (size_t k = 0; k < MAX_ALPHABET; k++)
      for (size_t l = 0; l < MAX_ALPHABET; l++)
        (*storage)[i][k][l] = INF;

  if (!(mod_data = json_find_member(dom, "modified_base")))
    mod_data = dom;

  if ((e = json_find_member(mod_data, identifier)) &&
      (e->tag == JSON_OBJECT)) {
    json_foreach(entry, e) {
      if ((entry->key) &&
          (entry->tag == JSON_NUMBER) &&
          (strlen(entry->key) == 4)) {
        /* encode sequence */
        for (i = 0; i < 4; i++) {
          enc[i] = (unsigned int)encode_letter_ref(md, entry->key[i], identifier);

          if (enc[i] == 0)
            break;
        }

        if (i == 4) {
          size_t t;

          num_params++;

          if (is_modified(enc[0]) || is_modified(enc[2])) {
            t = (*ptypes)[enc[0]][enc[2]];

            if (t)
              (*storage)[t][enc[3]][enc[1]] = (int)(entry->number_ * 100.);
            else
              param_ignored(identifier, entry->key);
          } else if (is_modified(enc[1]) || is_modified(enc[3])) {
            t = (*ptypes)[enc[3]][enc[1]];

            if (t)
              (*storage)[t][enc[0]][enc[2]] = (int)(entry->number_ * 100.);
            else
              param_ignored(identifier, entry->key);
          } else
            num_params--;
        }
      }
    }
  }

  return num_params;
}


PRIVATE unsigned int
parse_mismatch(JsonNode   *dom,
               const char *identifier,
               vrna_md_t  *md,
               size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
               int        (*storage)[MAX_PAIRS][MAX_ALPHABET][MAX_ALPHABET])
{
  unsigned char num_params = 0;
  size_t        i;
  unsigned int  enc[5] = {
    0, 0, 0, 0, 0
  };
  JsonNode      *entry, *e, *mod_data;

  /* go through storage and initialize */
  for (size_t i = 0; i < MAX_PAIRS; i++)
    for (size_t k = 0; k < MAX_ALPHABET; k++)
      for (size_t l = 0; l < MAX_ALPHABET; l++)
        (*storage)[i][k][l] = INF;

  if (!(mod_data = json_find_member(dom, "modified_base")))
    mod_data = dom;

  if ((e = json_find_member(mod_data, identifier)) &&
      (e->tag == JSON_OBJECT)) {
    json_foreach(entry, e) {
      if ((entry->key) &&
          (entry->tag == JSON_NUMBER) &&
          (strlen(entry->key) == 4)) {
        /* encode sequence */
        for (i = 0; i < 4; i++) {
          enc[i] = (unsigned int)encode_letter_ref(md, entry->key[i], identifier);

          if (enc[i] == 0)
            break;
        }

        /*
         *  Data is parsed as dangles 'inside' of base pair, but stored as outside,
         *  to conform to how ViennaRNA treats dangles and mismatches internally.
         *  So, we need to turn the base pair around for storage
         */
        if (i == 4) {
          size_t t;

          num_params++;

          if (is_modified(enc[0]) || is_modified(enc[2])) {
            t = (*ptypes)[enc[2]][enc[0]];

            if (t)
              (*storage)[NBPAIRS + t][enc[3]][enc[1]] = (int)(entry->number_ * 100.);
            else
              param_ignored(identifier, entry->key);
          } else if (is_modified(enc[1]) || is_modified(enc[3])) {
            (*storage)[ref_pair_type(md, enc[2], enc[0])][enc[3]][enc[1]] =
              (int)(entry->number_ * 100.);
          } else
            num_params--;
        }
      }
    }
  }

  return num_params;
}


PRIVATE unsigned int
parse_dangles(JsonNode   *dom,
              const char *identifier,
              vrna_md_t  *md,
              size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
              int        (*storage)[MAX_PAIRS][MAX_ALPHABET])
{
  unsigned char num_params = 0;
  size_t        i;
  unsigned int  enc[5] = {
    0, 0, 0, 0, 0
  };
  JsonNode      *entry, *e, *mod_data;

  /* go through storage and initialize */
  for (size_t i = 0; i < MAX_PAIRS; i++)
    for (size_t k = 0; k < MAX_ALPHABET; k++)
      (*storage)[i][k] = INF;

  if (!(mod_data = json_find_member(dom, "modified_base")))
    mod_data = dom;

  if ((e = json_find_member(mod_data, identifier)) &&
      (e->tag == JSON_OBJECT)) {
    json_foreach(entry, e) {
      if ((entry->key) &&
          (entry->tag == JSON_NUMBER) &&
          (strlen(entry->key) == 3)) {
        /* encode sequence */
        for (i = 0; i < 3; i++) {
          enc[i] = (unsigned int)encode_letter_ref(md, entry->key[i], identifier);

          if (enc[i] == 0)
            break;
        }

        /*
         *  Data is parsed as dangles 'inside' of base pair, but stored as outside,
         *  to conform to how ViennaRNA treats dangles and mismatches internally.
         *  So, we need to turn the base pair around for storage
         */
        if (i == 3) {
          size_t t;

          num_params++;

          if (is_modified(enc[0]) || is_modified(enc[1])) {
            t = (*ptypes)[enc[1]][enc[0]];

            if (t)
              (*storage)[NBPAIRS + t][enc[2]] = (int)(entry->number_ * 100.);
            else
              param_ignored(identifier, entry->key);
          } else if (is_modified(enc[2])) {
            (*storage)[ref_pair_type(md, enc[1], enc[0])][enc[2]] =
              (int)(entry->number_ * 100.);
          } else
            num_params--;
        }
      }
    }
  }

  return num_params;
}


PRIVATE unsigned int
parse_terminal(JsonNode   *dom,
               const char *identifier,
               vrna_md_t  *md,
               size_t     (*ptypes)[MAX_ALPHABET][MAX_ALPHABET],
               int        (*storage)[MAX_PAIRS])
{
  unsigned char num_params = 0;
  size_t        i;
  unsigned int  enc[5] = {
    0, 0, 0, 0, 0
  };
  JsonNode      *entry, *e, *mod_data;

  /* go through storage and initialize */
  for (size_t i = 0; i < MAX_PAIRS; i++)
    (*storage)[i] = INF;

  if (!(mod_data = json_find_member(dom, "modified_base")))
    mod_data = dom;

  if ((e = json_find_member(mod_data, identifier)) &&
      (e->tag == JSON_OBJECT)) {
    json_foreach(entry, e) {
      if ((entry->key) &&
          (entry->tag == JSON_NUMBER) &&
          (strlen(entry->key) == 2)) {
        /* encode sequence */
        for (i = 0; i < 2; i++) {
          enc[i] = (unsigned int)encode_letter_ref(md, entry->key[i], identifier);

          if (enc[i] == 0)
            break;
        }

        if (i == 2) {
          size_t t;

          num_params++;

          if (is_modified(enc[0]) || is_modified(enc[1])) {
            t = (*ptypes)[enc[0]][enc[1]];

            if (t)
              (*storage)[t] = (int)(entry->number_ * 100.);
            else
              param_ignored(identifier, entry->key);
          } else
            num_params--;
        }
      }
    }
  }

  return num_params;
}
