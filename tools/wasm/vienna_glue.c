/*
 * vienna_glue.c — the smallest C surface the browser needs.
 *
 * Deliberately thin: it calls RNAlib and returns what RNAlib returns. No
 * rounding, no reinterpretation, no fallback path. If a call cannot be made,
 * the caller gets a failure and reports the value as unavailable, rather
 * than receiving an approximation that reads like a measurement.
 *
 * Every entry point also reports the engine identity, because an MFE without
 * its version, parameter set, dangles model and temperature is not a
 * reproducible number. Eterna's benchmarking notes make the point concretely:
 * the dangles default is compiled in, not passed on the command line, and
 * Turner 1999 parameters alone do not reproduce the Vienna 1 model.
 */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <ViennaRNA/fold.h>
#include <ViennaRNA/part_func.h>
#include <ViennaRNA/model.h>
#include <ViennaRNA/utils/basic.h>

/* Present in some versions' headers and not others; fall back rather than
   fail the build over a version string. */
#ifndef VRNA_VERSION
#  ifdef PACKAGE_VERSION
#    define VRNA_VERSION PACKAGE_VERSION
#  else
#    define VRNA_VERSION "unknown"
#  endif
#endif

/* MFE fold. Writes dot-bracket into `structure` (caller allocates len+1).
   Returns the MFE in kcal/mol. */
double vi_fold(const char *seq, char *structure) {
  return (double) vrna_fold(seq, structure);
}

/*
 * Partition function. Returns the ensemble free energy and writes the
 * pair-probability-annotated structure into `structure`.
 *
 * The third parameter is an out-pointer for the pair list. NULL here because
 * this entry point reports ensemble energy only -- but that parameter is
 * precisely how per-pair probabilities come back, so it is the hook the
 * accessibility work will use rather than a dead argument.
 */
double vi_pf_fold(const char *seq, char *structure) {
  return (double) vrna_pf_fold(seq, structure, NULL);
}

const char *vi_version(void) { return VRNA_VERSION; }

/* Model identity, so the caller can record it verbatim as provenance. */
const char *vi_params_id(void) {
  static char buf[160];
  vrna_md_t md;
  vrna_md_set_default(&md);
  snprintf(buf, sizeof buf, "ViennaRNA %s; dangles=%d; temperature=%.1fC",
           VRNA_VERSION, md.dangles, md.temperature);
  return buf;
}
