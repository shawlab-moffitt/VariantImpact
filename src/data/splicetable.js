/**
 * splicetable.js — precomputed splice delta scores, committed to the repo.
 *
 * Scores are produced off-line on a GPU cluster by tools/cluster/, because
 * the model is a 697k-parameter CNN over a 10,000 nt receptive field and
 * cannot run in a browser. The table is sparse: variants whose delta scores
 * all fall below a threshold are omitted.
 *
 * THE DISTINCTION THIS MODULE EXISTS TO PRESERVE
 * Three outcomes that look alike in a report and are not alike at all:
 *
 *   SCORED, ABOVE THRESHOLD  the model predicts an effect; show the scores.
 *   SCORED, BELOW THRESHOLD  the model looked and found nothing. This is a
 *                            real negative and is reported as one.
 *   NOT SCORED               nothing looked. Reported as unavailable.
 *
 * Until this table exists every splice answer was the third kind while
 * reading like the second. The `scoredIntervals` recorded alongside the
 * entries are what make the difference knowable.
 */

import { getURL } from './http.js';
import { modelInference, unavailable } from '../core/evidence.js';

export const TABLE_DIR = new URL('../../data/splice/', import.meta.url).href;

/**
 * Interpretation bands from the SpliceAI paper, widely used as cut-offs.
 * They are conventions, not calibrated probabilities, and are labelled so.
 */
export const BANDS = Object.freeze([
  { min: 0.8, label: 'high precision', note: 'the cut-off the authors suggest when false positives are costly' },
  { min: 0.5, label: 'recommended', note: 'the authors\u2019 general-purpose cut-off' },
  { min: 0.2, label: 'high recall', note: 'a permissive cut-off; many hits here are not real' },
  { min: 0.0, label: 'below the usual cut-offs', note: 'scored, but under every conventional threshold' },
]);

export const bandFor = (d) => BANDS.find((b) => d >= b.min) || BANDS[BANDS.length - 1];

const cache = new Map();
let indexPromise = null;

/** Which genes have a table. Absent index means none do. */
export async function loadIndex({ force = false } = {}) {
  if (indexPromise && !force) return indexPromise;
  indexPromise = (async () => {
    try {
      const res = await fetch(`${TABLE_DIR}index.json`, { headers: { Accept: 'application/json' } });
      if (!res.ok) return { genes: {}, available: false };
      const d = await res.json();
      return { ...d, genes: d.genes || {}, available: true };
    } catch { return { genes: {}, available: false }; }
  })();
  return indexPromise;
}

export async function loadTable(symbol) {
  const key = String(symbol || '').toUpperCase();
  if (cache.has(key)) return cache.get(key);
  const idx = await loadIndex();
  if (!idx.genes[key]) return null;
  try {
    const { data } = await getURL(`${TABLE_DIR}${key}.json`);
    if (!data || data.schemaVersion !== 1) return null;
    // Index entries by position for lookup without a scan.
    const byPos = new Map();
    for (const e of data.entries || []) {
      if (!byPos.has(e[0])) byPos.set(e[0], []);
      byPos.get(e[0]).push(e);
    }
    const table = { ...data, byPos };
    cache.set(key, table);
    return table;
  } catch { return null; }
}

export function wasScored(table, pos) {
  if (!table?.scoredIntervals) return false;
  return table.scoredIntervals.some(([a, b]) => pos >= a && pos <= b);
}

/**
 * @param {Object} table
 * @param {{pos:number, alt:string}} variant  genomic position and alt allele
 */
export function lookup(table, variant) {
  if (!table) {
    return unavailable(
      'no precomputed splice scores are published for this gene. Scores are ' +
      'generated off-line by tools/cluster/ and committed per gene; a gene ' +
      'without a table has not been processed.'
    );
  }
  if (!variant?.pos || !variant.alt) {
    return unavailable('no genomic position and alternative allele to look up');
  }
  if (!wasScored(table, variant.pos)) {
    return unavailable(
      `position ${variant.pos} lies outside the region scored for ` +
      `${table.symbol} (scope: ${table.provenance.scope}). It was not ` +
      `assessed, which is not the same as having no effect.`,
      { detail: { notScored: true, scope: table.provenance.scope } }
    );
  }

  const hits = (table.byPos.get(variant.pos) || []).filter((e) => e[1] === variant.alt);
  const src = `${table.provenance.model}, computed ${table.provenance.computedAt.slice(0, 10)}` +
              ` on ${table.provenance.computedOn}`;

  if (!hits.length) {
    // Scored and discarded: a genuine negative, and worth saying so plainly.
    return modelInference(0, {
      units: 'delta score',
      source: src,
      method:
        `this variant was scored and every delta score fell below the ` +
        `retention threshold of ${table.provenance.threshold}`,
      detail: {
        belowThreshold: true,
        threshold: table.provenance.threshold,
        interpretation:
          'The model examined this variant and predicted no appreciable ' +
          'effect on splicing. This is a negative result, not a gap.',
        caveat:
          'A low delta score is evidence against a local splicing effect, ' +
          'not proof of none; the model misses some real events.',
      },
    });
  }

  const e = hits[0];
  const [, , dsAG, dsAL, dsDG, dsDL, dpAG, dpAL, dpDG, dpDL] = e;
  const scores = [
    { kind: 'acceptor gain', delta: dsAG, offset: dpAG },
    { kind: 'acceptor loss', delta: dsAL, offset: dpAL },
    { kind: 'donor gain', delta: dsDG, offset: dpDG },
    { kind: 'donor loss', delta: dsDL, offset: dpDL },
  ].sort((a, b) => b.delta - a.delta);
  const top = scores[0];
  const band = bandFor(top.delta);

  return modelInference(top.delta, {
    units: 'delta score',
    source: src,
    method:
      `maximum delta score over the four event types, within 50 nt of the ` +
      `variant; the strongest is ${top.kind} at offset ${top.offset} nt`,
    detail: {
      all: scores, top, band: band.label, bandNote: band.note,
      threshold: table.provenance.threshold,
      interpretation:
        `${top.kind} with a delta score of ${top.delta.toFixed(2)}, ` +
        `${top.offset === 0 ? 'at the variant' : `${Math.abs(top.offset)} nt ` +
        `${top.offset > 0 ? 'downstream' : 'upstream'}`} \u2014 ${band.label}.`,
      caveat:
        'Delta scores are conventions, not probabilities: 0.2, 0.5 and 0.8 ' +
        'are the cut-offs the SpliceAI authors proposed, and a score says ' +
        'nothing about which transcript or tissue an effect appears in.',
    },
  });
}
