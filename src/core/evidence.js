/**
 * evidence.js — provenance envelope for every value VariantImpact displays.
 *
 * Design rule for this whole application:
 *   A value may only reach the user wrapped in an Evidence object that names
 *   where it came from. There is deliberately no way to emit a bare number.
 *   When a quantity cannot be obtained, the correct output is UNAVAILABLE
 *   carrying a reason -- never a plausible-looking placeholder.
 *
 * This exists because the common failure mode of variant-interpretation web
 * tools is presenting a heuristic, a motif match and a benchmarked model
 * prediction in the same column, so the reader cannot tell which is which.
 */

/** Provenance classes, ordered from strongest to weakest epistemic standing. */
export const Provenance = Object.freeze({
  /** Deterministic consequence of the genetic code or of coordinate arithmetic.
   *  Reproducible exactly by hand. Example: translating a codon. */
  COMPUTED: 'computed',

  /** Copied from an authoritative external record, unmodified.
   *  Example: a UniProt MOD_RES feature, an Ensembl exon boundary. */
  ANNOTATED: 'annotated',

  /** A literal pattern match against a published consensus sequence.
   *  A match is NOT evidence the modification occurs. */
  MOTIF_MATCH: 'motif-match',

  /** Output of a statistical model fitted here, to data we can point at.
   *  Example: a PWM derived from annotated splice sites in the loaded set. */
  DERIVED_MODEL: 'derived-model',

  /** Output of a pretrained third-party model run in the browser.
   *  Carries the model identity so the claim is attributable. */
  MODEL_INFERENCE: 'model-inference',

  /** No trustworthy value exists. Rendered as such. */
  UNAVAILABLE: 'unavailable',
});

/** Human-facing labels and the caveat shown next to each provenance class. */
export const PROVENANCE_META = Object.freeze({
  [Provenance.COMPUTED]: {
    label: 'Computed',
    tone: 'strong',
    caveat: 'Deterministic; reproducible by hand from the reference sequence.',
  },
  [Provenance.ANNOTATED]: {
    label: 'Annotated',
    tone: 'strong',
    caveat: 'Taken verbatim from an external database record.',
  },
  [Provenance.MOTIF_MATCH]: {
    label: 'Motif match',
    tone: 'weak',
    caveat:
      'A sequence pattern match only. It does not establish that the ' +
      'modification occurs, nor that losing the pattern abolishes it.',
  },
  [Provenance.DERIVED_MODEL]: {
    label: 'Derived model',
    tone: 'medium',
    caveat:
      'Fitted in-browser from the annotated sites listed alongside it. ' +
      'Weak-signal model; not a substitute for a benchmarked predictor.',
  },
  [Provenance.MODEL_INFERENCE]: {
    label: 'Model inference',
    tone: 'medium',
    caveat:
      'Pretrained third-party model. Not calibrated for clinical use and ' +
      'not benchmarked on this locus.',
  },
  [Provenance.UNAVAILABLE]: {
    label: 'Unavailable',
    tone: 'absent',
    caveat: 'No validated source or model is available for this quantity.',
  },
});

/**
 * @typedef {Object} Evidence
 * @property {*} value            The value, or null when unavailable.
 * @property {string} provenance  One of Provenance.
 * @property {string} [units]
 * @property {string} source      Citable origin: DB + accession, model id, or
 *                                the rule that computed it.
 * @property {string} [method]    How it was obtained.
 * @property {string} [reason]    Why unavailable (UNAVAILABLE only).
 * @property {Object} [detail]    Supporting payload for the UI to expand.
 */

function make(provenance, value, opts = {}) {
  if (!Object.values(Provenance).includes(provenance)) {
    throw new Error(`evidence: unknown provenance "${provenance}"`);
  }
  if (provenance !== Provenance.UNAVAILABLE && !opts.source) {
    // Enforced, not advisory: a sourceless value is exactly what we are
    // trying to make impossible to render.
    throw new Error(
      `evidence: provenance "${provenance}" requires a source string`
    );
  }
  return Object.freeze({
    value: value === undefined ? null : value,
    provenance,
    units: opts.units,
    source: opts.source,
    method: opts.method,
    reason: opts.reason,
    detail: opts.detail,
  });
}

export const computed = (value, opts) => make(Provenance.COMPUTED, value, opts);
export const annotated = (value, opts) => make(Provenance.ANNOTATED, value, opts);
export const motifMatch = (value, opts) => make(Provenance.MOTIF_MATCH, value, opts);
export const derivedModel = (value, opts) => make(Provenance.DERIVED_MODEL, value, opts);
export const modelInference = (value, opts) => make(Provenance.MODEL_INFERENCE, value, opts);

/** The only correct way to report something we do not know. */
export function unavailable(reason, opts = {}) {
  if (!reason) throw new Error('evidence: unavailable requires a reason');
  return make(Provenance.UNAVAILABLE, null, { ...opts, reason, source: undefined });
}

export const isUnavailable = (e) => !e || e.provenance === Provenance.UNAVAILABLE;
export const isEvidence = (e) =>
  !!e && typeof e === 'object' && 'provenance' in e && 'value' in e;

/**
 * Render an Evidence for text output. Deliberately refuses to print a bare
 * value: the provenance tag travels with it.
 */
export function format(e) {
  if (!isEvidence(e)) throw new Error('evidence: not an Evidence object');
  const meta = PROVENANCE_META[e.provenance];
  if (!meta) {
    throw new Error(
      `evidence: not an Evidence object — unknown provenance "${e.provenance}"`
    );
  }
  if (isUnavailable(e)) return `unavailable (${e.reason})`;
  const v = typeof e.value === 'number' ? round(e.value, 4) : String(e.value);
  return `${v}${e.units ? ' ' + e.units : ''} [${meta.label}: ${e.source}]`;
}

export function round(x, dp) {
  if (typeof x !== 'number' || !Number.isFinite(x)) return x;
  const f = 10 ** dp;
  return Math.round(x * f) / f;
}

/**
 * Collect the distinct sources used by a report, for a provenance footer.
 */
export function collectSources(obj, acc = new Map()) {
  if (isEvidence(obj)) {
    if (obj.source) {
      const key = `${obj.provenance}::${obj.source}`;
      if (!acc.has(key)) acc.set(key, { provenance: obj.provenance, source: obj.source });
    }
    if (obj.detail) collectSources(obj.detail, acc);
    return acc;
  }
  if (Array.isArray(obj)) {
    for (const v of obj) collectSources(v, acc);
    return acc;
  }
  if (obj && typeof obj === 'object') {
    for (const v of Object.values(obj)) collectSources(v, acc);
    return acc;
  }
  return acc;
}
