/**
 * alphamissense.js — per-substitution pathogenicity from AlphaMissense.
 *
 * AlphaFold DB publishes, for each protein, a CSV of every possible amino-acid
 * substitution with an AlphaMissense score:
 *
 *     AF-<accession>-F1-aa-substitutions.csv
 *     protein_variant,am_pathogenicity,am_class
 *     V600E,0.9927,LPath
 *
 * This is a real, published, benchmarked model (Cheng et al., Science 2023),
 * so unlike the quantities this application refuses, a score here is a genuine
 * model output and is reported as MODEL_INFERENCE with its identity attached.
 *
 * LICENSING — READ BEFORE DEPLOYING COMMERCIALLY
 * AlphaMissense predictions are released by Google DeepMind under
 * CC BY-NC-SA 4.0: non-commercial use only, with attribution and share-alike.
 * That is compatible with academic research use but NOT with a commercial
 * product. The application states this next to every score.
 */

import { getURL } from './http.js';
import { modelInference, unavailable } from '../core/evidence.js';

export const LICENCE = 'CC BY-NC-SA 4.0 (non-commercial use only)';
export const CITATION =
  'Cheng J et al. (2023) Accurate proteome-wide missense variant effect ' +
  'prediction with AlphaMissense. Science 381:eadg7492';

/** AlphaMissense's own three-way classification. */
export const CLASSES = Object.freeze({
  LPath: { label: 'likely pathogenic', note: 'above the benchmarked high-precision threshold' },
  LBen: { label: 'likely benign', note: 'below the benchmarked high-precision threshold' },
  Amb: { label: 'ambiguous', note: 'between the two thresholds; the model does not commit' },
});

const tableCache = new Map();

/**
 * Fetch and index the substitution table for one accession.
 * ~14,000 rows for an average protein; cached in IndexedDB by the http layer.
 */
export async function loadTable(accession, { csvUrl = null } = {}) {
  const key = String(accession).toUpperCase();
  if (tableCache.has(key)) return tableCache.get(key);
  const url = csvUrl || `https://alphafold.ebi.ac.uk/files/AF-${key}-F1-aa-substitutions.csv`;
  const { data } = await getURL(url, { as: 'text' });
  const table = parseTable(data);
  tableCache.set(key, table);
  return table;
}

/** @returns {Map<string,{score:number,cls:string}>} keyed by e.g. "V600E" */
export function parseTable(csv) {
  const map = new Map();
  const lines = String(csv).split('\n');
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i].trim();
    if (!line || i === 0) continue;             // header
    const [variant, score, cls] = line.split(',');
    if (!variant || score === undefined) continue;
    const n = Number(score);
    if (!Number.isFinite(n)) continue;
    map.set(variant.trim().toUpperCase(), { score: n, cls: (cls || '').trim() });
  }
  return map;
}

/**
 * Look up one substitution.
 * @param {Map} table
 * @param {{position:number, from:string, to:string}} change
 */
export function lookup(table, change) {
  if (!table || !change?.position || !change.from || !change.to) {
    return unavailable('no protein substitution to look up');
  }
  const key = `${change.from}${change.position}${change.to}`.toUpperCase();
  const hit = table.get(key);
  if (!hit) {
    return unavailable(
      `AlphaMissense has no entry for ${key}. Its tables cover single ` +
      `amino-acid substitutions of the canonical UniProt sequence only, so ` +
      `nonsense, frameshift and indel changes are absent by design.`
    );
  }
  const meta = CLASSES[hit.cls] || { label: hit.cls, note: '' };
  return modelInference(hit.score, {
    units: 'AlphaMissense pathogenicity',
    source: `AlphaMissense via AlphaFold DB (${CITATION})`,
    method:
      `score for ${key} read from the published per-substitution table; ` +
      `0 = benign, 1 = pathogenic, with class "${hit.cls}" = ${meta.label}`,
    detail: {
      variant: key, class: hit.cls, classLabel: meta.label, classNote: meta.note,
      licence: LICENCE,
      caveat:
        'A proteome-wide predictor, not a clinical determination. It was ' +
        'calibrated on population and clinical databases, so it reflects ' +
        'those labels and is not independent evidence for a variant already ' +
        'in them. Do not use it alone to classify a variant.',
    },
  });
}

/** Every substitution at one position, for a saturation view of the residue. */
export function scanPosition(table, position, wtResidue) {
  if (!table || !position) return [];
  const out = [];
  for (const aa of 'ACDEFGHIKLMNPQRSTVWY') {
    if (aa === wtResidue) continue;
    const hit = table.get(`${wtResidue}${position}${aa}`.toUpperCase());
    if (hit) out.push({ to: aa, score: hit.score, cls: hit.cls });
  }
  return out.sort((a, b) => b.score - a.score);
}

/**
 * The question people actually ask — "what does the mutant structure look
 * like?" — is refused, with the reason.
 */
export function predictedMutantStructure() {
  return unavailable(
    'a predicted structure for the mutant protein is not offered. Structure ' +
    'predictors of the AlphaFold family are driven largely by the multiple ' +
    'sequence alignment, which a single substitution barely changes, so they ' +
    'return essentially the wild-type fold for most point mutations. ' +
    'Rendering the difference between those two models would be displaying ' +
    'prediction noise as though it were a structural effect. The scores and ' +
    'structural context above address the same question with methods that ' +
    'were actually benchmarked for it.',
    { detail: { wouldRequire: ['a folding model validated on point mutations', 'or experimental structures of both forms'] } }
  );
}
