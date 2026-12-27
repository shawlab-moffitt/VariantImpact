/**
 * splice.js — Phase 4: splice-site assessment.
 *
 * WHY THIS IS NOT SpliceAI
 * ------------------------
 * SpliceAI is a deep CNN using ~10 kb of flanking context. It cannot be
 * reimplemented from memory, and Illumina's SpliceAI2 terms treat public
 * tools built on its models or outputs as commercial use. Rather than ship
 * invented weights under a borrowed name, this module fits a transparent
 * position weight matrix FROM REAL ANNOTATED SPLICE SITES supplied at
 * runtime, reports how many sites it was fit on, shows the matrix, and
 * refuses to score at all when the training set is too small to mean
 * anything.
 *
 * A PWM captures only the core consensus. It does not model branch points,
 * exonic/intronic splicing enhancers and silencers, secondary structure, or
 * competition between sites. Scores are emitted as DERIVED_MODEL and must be
 * read as "this motif got weaker/stronger", never as "this exon is skipped".
 *
 * An ONNX slot is provided (scoreWithOnnxModel) so a properly licensed
 * splice model, e.g. an OpenSpliceAI export, can be dropped in and will then
 * be reported as MODEL_INFERENCE with its own identity.
 */

import { derivedModel, computed, annotated, unavailable } from '../core/evidence.js';
import { normalizeDNA, reverseComplement } from '../core/seq.js';

const BASES = ['A', 'C', 'G', 'T'];

/** Window conventions, in nucleotides relative to the exon/intron boundary. */
export const WINDOWS = Object.freeze({
  // Donor (5' splice site): last 3 exonic + first 6 intronic nt.
  donor: { exonic: 3, intronic: 6, length: 9, consensusOffset: 3 },
  // Acceptor (3' splice site): last 20 intronic + first 3 exonic nt.
  acceptor: { exonic: 3, intronic: 20, length: 23, consensusOffset: 20 },
});

/** Minimum annotated sites below which we refuse to produce a score. */
export const MIN_TRAINING_SITES = 12;

/**
 * Extract the sequence window around a transcript's annotated splice sites.
 * Returns sequences in TRANSCRIPT orientation.
 */
export function extractSpliceSites(tx) {
  const donors = [], acceptors = [];
  if (!tx.genomicSeq) return { donors, acceptors, incomplete: true };
  const st = tx.structure();

  for (const ex of st) {
    if (ex.donorGenomic !== null) {
      const seq = windowAt(tx, ex.donorGenomic, WINDOWS.donor, 'donor');
      if (seq) donors.push({ seq, exonNumber: ex.number, genomic: ex.donorGenomic });
    }
    if (ex.acceptorGenomic !== null) {
      const seq = windowAt(tx, ex.acceptorGenomic, WINDOWS.acceptor, 'acceptor');
      if (seq) acceptors.push({ seq, exonNumber: ex.number, genomic: ex.acceptorGenomic });
    }
  }
  return { donors, acceptors, incomplete: false };
}

/**
 * Sequence window around a boundary, in transcript orientation.
 * For a donor, `boundary` is the last exonic base; the window is
 * [last 3 exonic ... first 6 intronic].
 * For an acceptor, `boundary` is the first exonic base; the window is
 * [last 20 intronic ... first 3 exonic].
 */
function windowAt(tx, boundaryGenomic, win, kind) {
  const plus = tx.strand === 1;
  let start, end;
  if (kind === 'donor') {
    if (plus) { start = boundaryGenomic - win.exonic + 1; end = boundaryGenomic + win.intronic; }
    else      { start = boundaryGenomic - win.intronic;   end = boundaryGenomic + win.exonic - 1; }
  } else {
    if (plus) { start = boundaryGenomic - win.intronic;   end = boundaryGenomic + win.exonic - 1; }
    else      { start = boundaryGenomic - win.exonic + 1; end = boundaryGenomic + win.intronic; }
  }
  const g = tx.genomicSlice(start, end);
  if (g === null || g.length !== win.length) return null;
  const seq = plus ? g : reverseComplement(g);
  return /^[ACGT]+$/.test(seq) ? seq : null;
}

/**
 * Fit a position weight matrix from aligned site sequences.
 * Uses a Laplace pseudocount and scores as log2(p_observed / p_background).
 */
export function fitPWM(sequences, { pseudocount = 1, background = null } = {}) {
  const seqs = sequences.filter((s) => typeof s === 'string').map(normalizeDNA);
  if (!seqs.length) throw new Error('fitPWM: no sequences');
  const L = seqs[0].length;
  for (const s of seqs) {
    if (s.length !== L) throw new Error('fitPWM: sequences must be equal length');
  }
  // Background from overall base composition of the training windows unless given.
  const bg = background || baseComposition(seqs.join(''));
  const counts = Array.from({ length: L }, () => ({ A: 0, C: 0, G: 0, T: 0 }));
  for (const s of seqs) {
    for (let i = 0; i < L; i++) {
      if (counts[i][s[i]] !== undefined) counts[i][s[i]]++;
    }
  }
  const freq = [], logOdds = [];
  for (let i = 0; i < L; i++) {
    const total = BASES.reduce((n, b) => n + counts[i][b] + pseudocount, 0);
    const f = {}, lo = {};
    for (const b of BASES) {
      f[b] = (counts[i][b] + pseudocount) / total;
      lo[b] = Math.log2(f[b] / bg[b]);
    }
    freq.push(f); logOdds.push(lo);
  }
  return {
    length: L, n: seqs.length, counts, freq, logOdds, background: bg,
    informationContent: freq.map((f) =>
      2 + BASES.reduce((s, b) => s + (f[b] > 0 ? f[b] * Math.log2(f[b]) : 0), 0)
    ),
    consensus: freq.map((f) => BASES.reduce((a, b) => (f[b] > f[a] ? b : a), 'A')).join(''),
  };
}

export function baseComposition(s) {
  const t = normalizeDNA(s);
  const c = { A: 0, C: 0, G: 0, T: 0 };
  let n = 0;
  for (const ch of t) if (c[ch] !== undefined) { c[ch]++; n++; }
  if (!n) return { A: 0.25, C: 0.25, G: 0.25, T: 0.25 };
  return { A: c.A / n, C: c.C / n, G: c.G / n, T: c.T / n };
}

/** Log-odds score of a window under a PWM. */
export function scoreWindow(seq, pwm) {
  const s = normalizeDNA(seq);
  if (s.length !== pwm.length) return null;
  let total = 0;
  for (let i = 0; i < s.length; i++) {
    const lo = pwm.logOdds[i][s[i]];
    if (lo === undefined) return null;      // N or ambiguity: refuse
    total += lo;
  }
  return total;
}

/**
 * Build both PWMs from a set of transcripts whose annotation we trust.
 * Returns evidence-wrapped models, or UNAVAILABLE when under-powered.
 */
export function buildSpliceModels(transcripts, { sourceLabel } = {}) {
  // De-duplicate by genomic site: isoforms of one gene share most of their
  // splice sites, and counting a site once per transcript would inflate the
  // reported n without adding any information.
  const donorMap = new Map(), acceptorMap = new Map(), provenanceTx = [];
  for (const tx of transcripts) {
    const { donors, acceptors } = extractSpliceSites(tx);
    for (const d of donors) donorMap.set(`${tx.chrom}:${d.genomic}`, d.seq);
    for (const a of acceptors) acceptorMap.set(`${tx.chrom}:${a.genomic}`, a.seq);
    if (donors.length || acceptors.length) provenanceTx.push(tx.id);
  }
  const donorSeqs = [...donorMap.values()];
  const acceptorSeqs = [...acceptorMap.values()];
  const src = sourceLabel || `annotated splice sites of ${provenanceTx.join(', ') || 'no transcript'}`;

  const mk = (seqs, kind) => {
    if (seqs.length < MIN_TRAINING_SITES) {
      return unavailable(
        `only ${seqs.length} annotated ${kind} site(s) available; ` +
        `at least ${MIN_TRAINING_SITES} are required before a position weight ` +
        `matrix carries any signal. Load more transcripts to enable ${kind} scoring.`,
        { detail: { available: seqs.length, required: MIN_TRAINING_SITES, kind } }
      );
    }
    const pwm = fitPWM(seqs);
    return derivedModel(pwm, {
      source: src,
      method:
        `position weight matrix over a ${pwm.length} nt window, fit on ${pwm.n} ` +
        `unique annotated ${kind} sites with a Laplace pseudocount; scores are ` +
        `log2(observed / background base composition)`,
      detail: { consensus: pwm.consensus, n: pwm.n, trainedOn: provenanceTx },
    });
  };

  return { donor: mk(donorSeqs, 'donor'), acceptor: mk(acceptorSeqs, 'acceptor') };
}

/**
 * Compare authentic splice-site strength between wild-type and mutant.
 * Only reports sites whose window actually contains the variant.
 */
export function compareAuthenticSites(tx, mutTx, variant, models) {
  const results = [];
  const wtSites = extractSpliceSites(tx);
  const mutSites = extractSpliceSites(mutTx);

  for (const kind of ['donors', 'acceptors']) {
    const modelKey = kind === 'donors' ? 'donor' : 'acceptor';
    const model = models[modelKey];
    const wtList = wtSites[kind], mutList = mutSites[kind];
    for (let i = 0; i < wtList.length; i++) {
      const wt = wtList[i], mu = mutList[i];
      if (!mu || wt.seq === mu.seq) continue;      // variant not in this window
      if (model.provenance === 'unavailable') {
        results.push({
          kind: modelKey, exonNumber: wt.exonNumber,
          wtSeq: computed(wt.seq, { source: 'reference locus sequence' }),
          mutSeq: computed(mu.seq, { source: 'mutant locus sequence' }),
          score: model,                            // propagate the refusal
        });
        continue;
      }
      const pwm = model.value;
      const sWt = scoreWindow(wt.seq, pwm);
      const sMut = scoreWindow(mu.seq, pwm);
      results.push({
        kind: modelKey,
        exonNumber: wt.exonNumber,
        genomic: wt.genomic,
        wtSeq: computed(wt.seq, { source: 'reference locus sequence' }),
        mutSeq: computed(mu.seq, { source: 'mutant locus sequence' }),
        wtScore: derivedModel(sWt, { units: 'bits', source: model.source, method: model.method }),
        mutScore: derivedModel(sMut, { units: 'bits', source: model.source, method: model.method }),
        delta: derivedModel(sMut - sWt, {
          units: 'bits', source: model.source,
          method: 'mutant minus wild-type log-odds of the same window',
        }),
        canonicalDinucleotide: canonicalCheck(wt.seq, mu.seq, modelKey),
      });
    }
  }
  return results;
}

/**
 * The GT/AG dinucleotide is a hard requirement of U2-type splicing, so its
 * loss is a structural fact, not a model output.
 */
function canonicalCheck(wtSeq, mutSeq, kind) {
  const win = WINDOWS[kind];
  const get = (s) => kind === 'donor'
    ? s.slice(win.consensusOffset, win.consensusOffset + 2)
    : s.slice(win.consensusOffset - 2, win.consensusOffset);
  const expect = kind === 'donor' ? 'GT' : 'AG';
  const wt = get(wtSeq), mu = get(mutSeq);
  if (wt === expect && mu !== expect) {
    return computed(`canonical ${expect} lost (${wt} \u2192 ${mu})`, {
      source: 'reference and mutant sequence at the invariant dinucleotide',
      method:
        'direct inspection of the invariant intronic dinucleotide required ' +
        'by the U2 spliceosome',
      detail: { wt, mutant: mu, invariant: true },
    });
  }
  if (wt !== expect) {
    return annotated(`non-canonical site in the reference (${wt}); may be U12-type`, {
      source: 'reference sequence at the annotated boundary',
    });
  }
  return computed(`canonical ${expect} retained`, {
    source: 'reference and mutant sequence at the invariant dinucleotide',
  });
}

/**
 * Scan a window of sequence for positions scoring above a threshold, to flag
 * candidate cryptic sites created or strengthened by the variant.
 */
export function scanCrypticSites(tx, mutTx, variant, models, { flank = 100, thresholdBits = null } = {}) {
  const out = { donor: [], acceptor: [] };
  for (const kind of ['donor', 'acceptor']) {
    const model = models[kind];
    if (model.provenance === 'unavailable') { out[kind] = model; continue; }
    const pwm = model.value;
    const win = WINDOWS[kind];
    // Threshold defaults to the weakest authentic site in the training set,
    // so "cryptic" means "as strong as a real site here", not an arbitrary cut.
    const authentic = extractSpliceSites(tx)[kind === 'donor' ? 'donors' : 'acceptors']
      .map((s) => scoreWindow(s.seq, pwm)).filter((x) => x !== null);
    const thr = thresholdBits ?? (authentic.length ? Math.min(...authentic) : null);
    if (thr === null) { out[kind] = unavailable('no authentic site available to calibrate a threshold'); continue; }

    const lo = variant.pos - flank, hi = variant.pos + flank;
    const wtSeq = tx.genomicSlice(lo, hi);
    const mutSeq = mutTx.genomicSlice(lo, hi);
    if (wtSeq === null || mutSeq === null) {
      out[kind] = unavailable('loaded locus does not cover the scan window');
      continue;
    }
    const hits = [];
    let scored = 0, unscorable = 0;
    const attempted = mutSeq.length - win.length + 1;
    for (let i = 0; i + win.length <= mutSeq.length; i++) {
      const mw = mutSeq.slice(i, i + win.length);
      const ww = wtSeq.slice(i, i + win.length);
      // A window containing N cannot be scored. Since schema 2 stores exon
      // neighbourhoods and pads the rest with N, that now happens routinely
      // near the edge of a stored segment -- so these are counted and
      // reported rather than skipped quietly. A scan that could not read
      // most of its window must not come back looking like a clean negative.
      if (!/^[ACGT]+$/.test(mw) || !/^[ACGT]+$/.test(ww)) { unscorable++; continue; }
      const sm = scoreWindow(mw, pwm), sw = scoreWindow(ww, pwm);
      if (sm === null || sw === null) { unscorable++; continue; }
      scored++;
      if (sm >= thr && sm > sw) {
        hits.push({
          genomicPos: lo + i,
          window: mw,
          wtScore: sw, mutScore: sm, gain: sm - sw,
        });
      }
    }
    hits.sort((a, b) => b.gain - a.gain);
    out[kind] = derivedModel(hits.slice(0, 10), {
      source: model.source,
      method:
        `windows within ±${flank} nt scoring at or above the weakest authentic ` +
        `${kind} site in the training set (${thr.toFixed(2)} bits) and higher ` +
        `than wild-type at the same position`,
      detail: {
        thresholdBits: thr,
        scanned: scored,
        windowsAttempted: attempted,
        windowsUnscorable: unscorable,
        coverage: attempted ? scored / attempted : 0,
        calibratedOn: 'weakest authentic site',
        ...(unscorable ? {
          incomplete: true,
          caveat:
            `${unscorable} of ${attempted} windows could not be scored because the ` +
            `reference sequence there is not stored (the cache keeps exon ` +
            `neighbourhoods, not whole introns). Those positions were NOT ` +
            `assessed; an empty result here is not evidence against a cryptic site.`,
        } : {}),
      },
    });
  }
  return out;
}

/**
 * Slot for a properly licensed ONNX splice model. Returns UNAVAILABLE until
 * one is configured, rather than falling back to the PWM under another name.
 */
export async function scoreWithOnnxModel(config /* {modelUrl, name, license} */) {
  if (!config || !config.modelUrl) {
    return unavailable(
      'no ONNX splice model configured. The PWM above is a consensus model ' +
      'only. To obtain calibrated delta-score predictions, configure a ' +
      'licence-compatible model (e.g. an OpenSpliceAI ONNX export) in ' +
      'config/models.json; note that Illumina\u2019s SpliceAI2 terms restrict ' +
      'use in public prediction tools.',
      { detail: { configured: false } }
    );
  }
  return unavailable(
    `ONNX splice inference is not implemented in this release for ${config.name}; ` +
    'the model slot is declared so predictions are never silently substituted ' +
    'by the PWM.',
    { detail: { configured: true, model: config.name } }
  );
}
