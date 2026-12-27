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

/*
 * Structure layout.
 *
 * The header IS installed -- an earlier check said otherwise, but that check
 * was killed by a set -e bug before it could print. What it does not declare
 * is naview_xy_coordinates. The compiler said so and named the alternative:
 *
 *   error: call to undeclared function 'naview_xy_coordinates'
 *   note: 'simple_xy_coordinates' declared here
 *
 * So the simple layout it is. It draws loops as regular polygons rather than
 * naview's nicer spacing, which is a cosmetic difference in a diagram whose
 * job is to show where one base sits; it is the algorithm ViennaRNA ships
 * and declares, which matters more than prettiness.
 */
#include <ViennaRNA/plotting/layouts.h>
#if defined(__has_include)
#  if __has_include(<ViennaRNA/utils/structures.h>)
#    include <ViennaRNA/utils/structures.h>
#  endif
#endif

/*
 * Engine version.
 *
 * The first build printed "ViennaRNA unknown", because VRNA_VERSION is not
 * in the headers this includes -- it lives in the configure-generated
 * vrna_config.h. "unknown" is not an acceptable answer here: the entire
 * reason this function exists is that an MFE without its engine version,
 * parameter set, dangles model and temperature cannot be reproduced, and a
 * provenance field that says "unknown" is worse than none because it looks
 * like it was checked.
 *
 * So: take it from the header when present, otherwise from the build script,
 * which knows exactly which tarball it downloaded. Only if both are missing
 * does it fail the build, which is the right outcome -- better a broken
 * build than values stamped with a version nobody can confirm.
 */
#if defined(__has_include)
#  if __has_include(<ViennaRNA/vrna_config.h>)
#    include <ViennaRNA/vrna_config.h>
#  endif
#endif

#ifndef VRNA_VERSION
#  ifdef VI_BUILD_VERSION
#    define VRNA_VERSION VI_BUILD_VERSION
#  elif defined(PACKAGE_VERSION)
#    define VRNA_VERSION PACKAGE_VERSION
#  else
#    error "no ViennaRNA version available; refusing to stamp values 'unknown'"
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

/*
 * Layout coordinates for a secondary structure.
 *
 * Writes one (x, y) per base into caller-allocated float arrays and returns
 * the number written, or 0 on failure.
 *
 * Computing the layout here rather than in JavaScript matters for the same
 * reason the folding does: a hand-rolled layout would be a different
 * algorithm wearing the same name, and the picture would stop matching the
 * structure the energies were computed from.
 */
int vi_layout_coords(const char *structure, float *x, float *y) {
  if (!structure || !x || !y) return 0;
  short *pt = vrna_ptable(structure);
  if (!pt) return 0;
  int n = (int) strlen(structure);
  /* simple_xy_coordinates fills the arrays and returns 0 even on success;
     its return value is not a count. Reporting it as one made the caller
     discard a correct layout. */
  (void) simple_xy_coordinates(pt, x, y);
  free(pt);
  return n;
}
