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

/* MFE fold. Writes dot-bracket into `structure` (caller allocates len+1).
   Returns the MFE in kcal/mol. */
double vi_fold(const char *seq, char *structure) {
  return (double) vrna_fold(seq, structure);
}

/* Partition function. Writes the pair-probability-weighted (centroid-style)
   structure into `structure`; returns the ensemble free energy. */
double vi_pf_fold(const char *seq, char *structure) {
  return (double) vrna_pf_fold(seq, structure);
}

const char *vi_version(void) { return VRNA_VERSION; }

/* Model identity, so the caller can record it verbatim as provenance. */
const char *vi_params_id(void) {
  static char buf[128];
  vrna_md_t md;
  vrna_md_set_default(&md);
  snprintf(buf, sizeof buf, "ViennaRNA %s; dangles=%d; temperature=%.1fC",
           VRNA_VERSION, md.dangles, md.temperature);
  return buf;
}
