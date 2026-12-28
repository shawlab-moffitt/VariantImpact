/**
 * rnafold.js — RNA secondary structure, from ViennaRNA compiled to WebAssembly.
 *
 * WHAT THIS IS, AND WHAT IT IS NOT
 * A minimum free energy is a thermodynamic calculation over measured
 * nearest-neighbour parameters. That is why it is reported as COMPUTED and
 * not as a model inference: unlike a protein stability predictor, nothing
 * here is a trained guess.
 *
 * The inference from a folding change to a splicing change is an entirely
 * different claim, and this module never makes it. It returns energies,
 * structures and their differences. Whether a hairpin's destabilisation
 * alters exon recognition depends on what binds there, in which tissue, at
 * what concentration -- none of which a folding energy knows. The caller
 * gets numbers and the caveat; it does not get a verdict.
 *
 * WINDOW DEPENDENCE
 * MFE folding has no natural boundary: a sequence folds differently
 * depending on how much of its neighbourhood you give it. A delta computed
 * over 100 nt and one computed over 400 nt are different quantities, and
 * they can disagree in sign. So every result states its window, several
 * windows are computed by default, and disagreement between them is
 * reported rather than averaged away.
 *
 * LICENCE
 * ViennaRNA is not under this repository's licence. Its terms permit free
 * use and modification but no redistribution for a fee beyond media costs,
 * and require credit to the authors and to the Institute for Theoretical
 * Chemistry, University of Vienna. That credit travels in the `source` of
 * every value this module produces, which is also where it is most useful.
 */

import { computed, unavailable } from '../core/evidence.js';
import { reverseComplement } from '../core/seq.js';

export const MODULE_URL = new URL('../../public/wasm/vienna.mjs', import.meta.url).href;

export const ATTRIBUTION =
  'ViennaRNA Package (Lorenz et al. 2011), Institute for Theoretical ' +
  'Chemistry, University of Vienna';

/** Windows, in nt either side of the variant. The document this feature
 *  was specified from asks for exactly these three. */
export const WINDOWS = Object.freeze([50, 100, 200]);

/** Folding is computed only this close to a junction. Beyond it the question
 *  the number would answer is not the question the report is asking. */
export const NEAR_JUNCTION_NT = 200;

/** Sequence taken either side of the variant, enough to serve the widest
 *  window without re-slicing per window. */
export const CONTEXT_NT = 250;

let modulePromise = null;
let engineId = null;

/**
 * Load the engine. 764 kB, so it is fetched on first use rather than on
 * page load: a user who never asks about folding never pays for it.
 */
export async function loadEngine({ url = MODULE_URL } = {}) {
  if (modulePromise) return modulePromise;
  modulePromise = (async () => {
    const mod = await import(/* webpackIgnore: true */ url);
    const M = await mod.default();
    engineId = M.UTF8ToString(M.ccall('vi_params_id', 'number', [], []));
    return M;
  })().catch((e) => { modulePromise = null; throw e; });
  return modulePromise;
}

export const engineIdentity = () => engineId;

/** True if the engine has been loaded; lets callers avoid a needless fetch. */
export const isLoaded = () => modulePromise !== null && engineId !== null;

const RNA_OK = /^[ACGU]+$/;

/**
 * Put a genomic slice into transcript orientation.
 *
 * RNA is folded as it is transcribed, and folding is not strand-symmetric:
 * over 300 random 120-mers, a sequence and its reverse complement gave the
 * same MFE twice, differing by 5.5 kcal/mol on average. Worse for this tool,
 * a variant's ddG came out with the OPPOSITE SIGN in 81 of 300 cases. On a
 * minus-strand gene, folding the plus strand does not give a slightly worse
 * answer; it gives a confident wrong one about a quarter of the time.
 *
 * @param {string} seq    plus-strand genomic sequence
 * @param {number} index  0-based index of the variant within `seq`
 * @param {string} alt    alternate allele, on the plus strand as reported
 * @param {1|-1} strand
 */
export function toTranscriptOrientation(seq, index, alt, strand) {
  if (strand !== -1) return { seq, index, alt };
  const flipped = reverseComplement(seq);
  return {
    seq: flipped,
    index: seq.length - 1 - index,
    alt: reverseComplement(alt),
  };
}

/** DNA to RNA, uppercased. Anything ambiguous is rejected rather than guessed. */
export function toRNA(seq) {
  const s = String(seq || '').toUpperCase().replace(/T/g, 'U');
  return RNA_OK.test(s) ? s : null;
}

/**
 * Fold one sequence. Returns { structure, mfe } or null when the sequence
 * cannot be folded. N is not a base: a window containing one is refused
 * rather than silently folded as though the unknown position were absent.
 */
export async function fold(sequence) {
  const seq = toRNA(sequence);
  if (!seq) return null;
  const M = await loadEngine();
  const n = seq.length;
  const sp = M._malloc(n + 1);
  const st = M._malloc(n + 1);
  try {
    M.stringToUTF8(seq, sp, n + 1);
    const mfe = M.ccall('vi_fold', 'number', ['number', 'number'], [sp, st]);
    return { structure: M.UTF8ToString(st), mfe, length: n };
  } finally {
    M._free(sp);
    M._free(st);
  }
}

/**
 * Layout coordinates for a structure, from ViennaRNA's own layout code.
 *
 * Returns one {x, y} per base, or null when the loaded engine predates this
 * export. Null rather than a thrown error, and rather than a layout computed
 * here: a module built before vi_naview_coords existed is still a perfectly
 * good folding engine, so the report keeps its numbers and loses only the
 * picture. Substituting a hand-rolled layout would be worse than no picture,
 * because the drawing would no longer match the structure the energies
 * describe.
 */
export async function layoutCoords(structure) {
  if (!structure) return null;
  const M = await loadEngine();
  if (typeof M._vi_layout_coords !== 'function') return null;
  const n = structure.length;
  const sp = M._malloc(n + 1);
  const xp = M._malloc(4 * (n + 2));
  const yp = M._malloc(4 * (n + 2));
  try {
    M.stringToUTF8(structure, sp, n + 1);
    // The return value is NOT a count. simple_xy_coordinates fills the
    // arrays and returns 0 even on success, which the first version of this
    // treated as failure and threw a perfectly good layout away. So the
    // arrays are judged on their contents instead.
    M.ccall('vi_layout_coords', 'number',
            ['number', 'number', 'number'], [sp, xp, yp]);
    const out = [];
    for (let i = 0; i < n; i++) {
      out.push({
        x: M.HEAPF32[(xp >> 2) + i],
        y: M.HEAPF32[(yp >> 2) + i],
      });
    }
    if (!out.every((c) => Number.isFinite(c.x) && Number.isFinite(c.y))) return null;
    // Untouched memory reads as zeros, which are finite and would draw every
    // base on one point. A real layout has extent.
    const spread = Math.max(...out.map((c) => c.x)) - Math.min(...out.map((c) => c.x))
                 + Math.max(...out.map((c) => c.y)) - Math.min(...out.map((c) => c.y));
    return spread > 1e-6 ? out : null;
  } catch {
    return null;
  } finally {
    M._free(sp); M._free(xp); M._free(yp);
  }
}

/** Paired/unpaired string comparison: which positions changed partner state. */
export function pairingDelta(refStruct, altStruct) {
  if (!refStruct || !altStruct || refStruct.length !== altStruct.length) return null;
  const gained = [], lost = [];
  for (let i = 0; i < refStruct.length; i++) {
    const r = refStruct[i] !== '.', a = altStruct[i] !== '.';
    if (!r && a) gained.push(i);
    else if (r && !a) lost.push(i);
  }
  return { gained, lost, changed: gained.length + lost.length };
}

/**
 * Fold the reference and alternate sequences over one window around a
 * variant and report the signed difference.
 *
 * @param {string} context   reference sequence containing the variant
 * @param {number} index     0-based index of the variant within `context`
 * @param {string} alt       alternate base
 * @param {number} flank     nt either side
 */
export async function foldPair(context, index, alt, flank) {
  const full = toRNA(context);
  const altBase = toRNA(alt);
  if (!full || !altBase || altBase.length !== 1) return null;
  if (index < 0 || index >= full.length) return null;

  const lo = Math.max(0, index - flank);
  const hi = Math.min(full.length, index + flank + 1);
  const refWin = full.slice(lo, hi);
  const i = index - lo;
  const altWin = refWin.slice(0, i) + altBase + refWin.slice(i + 1);

  const [r, a] = await Promise.all([fold(refWin), fold(altWin)]);
  if (!r || !a) return null;

  return {
    flank,
    window: { start: lo, end: hi - 1, length: refWin.length },
    variantIndex: i,
    truncated: (index - flank) < 0 || (index + flank + 1) > full.length,
    reference: { ...r, sequence: refWin },
    alternate: { ...a, sequence: altWin },
    ddG: a.mfe - r.mfe,
    pairing: pairingDelta(r.structure, a.structure),
  };
}

/**
 * The reportable result: the same variant folded over every window.
 *
 * Returns Evidence. The value is the ddG at the middle window, because a
 * single number is what a report will quote -- but `detail.windows` carries
 * all of them, and `detail.consistent` says whether they agree in sign. A
 * ddG that flips sign between windows is not a weaker result; it is a
 * different result, and quoting one window of it would be a choice
 * presented as a measurement.
 */
export async function foldingChange(context, index, alt,
                                    { windows = WINDOWS, junctions = [], exonic = [] } = {}) {
  let results;
  try {
    results = await Promise.all(windows.map((f) => foldPair(context, index, alt, f)));
  } catch (e) {
    return unavailable(`the folding engine could not be run: ${e.message}`);
  }
  const ok = results.filter(Boolean);
  if (!ok.length) {
    return unavailable(
      'the sequence around this position could not be folded. Either it is ' +
      'not stored in the reference cache, or it contains positions that are ' +
      'not A, C, G or U.');
  }

  // Agreement has two parts, and checking only the first is not enough.
  //
  // MAPT +19C>G makes the case: over +/-50, +/-100 and +/-200 nt of real
  // genomic context it gives -2.8, -2.1 and -4.7 kcal/mol. Every sign is
  // negative, so a sign test calls that consistent -- while the value a
  // report would quote is less than half what an equally defensible window
  // says. Magnitude has to be checked too, or the number carries a
  // confidence the windows do not support.
  // Every window gets coordinates, not just the quoted one. The windows
  // disagree about the size of the change, sometimes by more than the
  // quoted value itself, and a report that shows one picture beside a table
  // of three numbers invites the reader to treat that picture as the
  // structure. Three pairs make the window-dependence visible instead of
  // asserting it in a caveat nobody reads. Layout is cheap next to folding,
  // which has already been done for all three.
  const layoutFor = async (w) => {
    const [rc, ac] = await Promise.all([
      layoutCoords(w.reference.structure),
      layoutCoords(w.alternate.structure),
    ]);
    if (!rc || !ac) return null;
    // Junction positions, moved from full-context into window coordinates
    // and dropped when they fall outside it. Clamping one to an edge would
    // draw the splice site at a nucleotide it is not at, which is worse
    // than not drawing it: the whole reason to show the junction is that
    // the hairpin sequesters it, so a junction in the wrong place argues
    // for a mechanism that is not there.
    const len = w.reference.sequence.length;
    const inWindow = junctions
      .map((j) => ({ ...j, index: j.index - w.window.start }))
      .filter((j) => j.index >= 0 && j.index < len);
    // Exonic stretches, clipped to the window. A stretch that only overlaps
    // it is kept as the overlapping part: the reader is being shown where
    // the exon is, and a clipped edge at the window border is honest, where
    // dropping it would paint exon as intron.
    const exonBands = exonic
      .map((r) => ({ start: r.start - w.window.start, end: r.end - w.window.start }))
      .map((r) => ({ start: Math.max(0, r.start), end: Math.min(len - 1, r.end) }))
      .filter((r) => r.start <= r.end);
    return {
      flank: w.flank,
      ddG: Number(w.ddG.toFixed(2)),
      variantIndex: w.variantIndex,
      junctions: inWindow,
      exonic: exonBands,
      reference: { sequence: w.reference.sequence, structure: w.reference.structure, coords: rc },
      alternate: { sequence: w.alternate.sequence, structure: w.alternate.structure, coords: ac },
    };
  };

  const quoted = ok.find((w) => w.flank === 100) || ok[Math.floor(ok.length / 2)];
  let layouts = [];
  let layout = null;
  try {
    // One window failing to lay out must not cost the others their picture.
    const settled = await Promise.all(ok.map((w) => layoutFor(w).catch(() => null)));
    layouts = settled.filter(Boolean);
    layout = layouts.find((l) => l.flank === quoted.flank) || null;
  } catch { layouts = []; layout = null; }

  const signs = new Set(ok.map((w) => (w.ddG > 0.01 ? '+' : w.ddG < -0.01 ? '-' : '0')));
  const sameSign = signs.size === 1;
  const vals = ok.map((w) => w.ddG);
  const spread = Math.max(...vals) - Math.min(...vals);
  const largest = Math.max(...vals.map(Math.abs));
  const sameMagnitude = spread <= Math.max(1.0, 0.5 * largest);
  const consistent = sameSign && sameMagnitude;
  const mid = ok.find((w) => w.flank === 100) || ok[Math.floor(ok.length / 2)];
  const truncated = ok.filter((w) => w.truncated).map((w) => w.flank);

  return computed(Number(mid.ddG.toFixed(2)), {
    units: 'kcal/mol',
    source: `${engineId || 'ViennaRNA'} — ${ATTRIBUTION}`,
    method:
      `minimum free energy of the alternate sequence minus the reference, ` +
      `folded over \u00b1${mid.flank} nt`,
    detail: {
      windows: ok.map((w) => ({
        flank: w.flank,
        length: w.window.length,
        referenceMfe: Number(w.reference.mfe.toFixed(2)),
        alternateMfe: Number(w.alternate.mfe.toFixed(2)),
        ddG: Number(w.ddG.toFixed(2)),
        referenceStructure: w.reference.structure,
        alternateStructure: w.alternate.structure,
        pairsChanged: w.pairing ? w.pairing.changed : null,
        truncated: w.truncated,
      })),
      quotedWindow: mid.flank,
      layout,
      layouts,
      consistent,
      sameSign,
      spread: Number(spread.toFixed(2)),
      ...(consistent ? {} : {
        windowWarning:
          (sameSign
            ? `every window agrees on the direction, but the size ranges over ` +
              `${spread.toFixed(2)} kcal/mol (${Math.min(...vals).toFixed(2)} to ` +
              `${Math.max(...vals).toFixed(2)}). `
            : 'the windows do not even agree on the direction of the change. ') +
          'MFE folding has no natural boundary, so these are different ' +
          'quantities rather than better and worse estimates of one. The ' +
          'quoted value should not be carried away from this table on its own.',
      }),
      ...(truncated.length ? {
        truncatedWindows: truncated,
        truncationNote:
          `windows \u00b1${truncated.join(', \u00b1')} nt ran past the stored ` +
          `sequence and were folded short, so they cover less context than ` +
          `their label suggests`,
      } : {}),
      interpretation:
        'A negative value means the alternate sequence folds more stably. ' +
        'That is all it means.',
      caveat:
        'This is a folding energy, not a splicing prediction. Whether a ' +
        'structural change alters exon recognition depends on which factors ' +
        'bind, in which tissue, at what concentration \u2014 none of which a ' +
        'free energy knows. Treat agreement with a published splicing ' +
        'direction as consistent with a mechanism, never as evidence of one.',
    },
  });
}
