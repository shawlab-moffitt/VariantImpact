/**
 * cbioportal.js — how often this residue is mutated in sequenced tumours.
 *
 * Public REST API, no key: https://www.cbioportal.org/api
 *
 * WHAT THIS IS, AND IS NOT
 * A count of how many samples in one sequenced cohort carry a mutation at a
 * residue. It is NOT a population frequency, and NOT cancer incidence. The
 * default cohort, MSK-IMPACT, is a targeted gene panel applied to patients
 * referred for clinical sequencing, overwhelmingly with advanced disease, so
 * it is enriched for exactly the genes and cancers that get tested. Read a
 * count as "this change recurs in tumours that were sequenced", nothing more.
 *
 * Recurrence is also not causation: a hotspot can be a passenger in a
 * hypermutated context. What a high count does establish is that the change
 * is observed repeatedly rather than being a private variant.
 */

import { getURL } from './http.js';
import { annotated, computed, unavailable } from '../core/evidence.js';

export const API = 'https://www.cbioportal.org/api';

/** Cohorts offered. Each is one study with a mutation profile and sample list. */
export const COHORTS = Object.freeze({
  msk_impact_2017: {
    studyId: 'msk_impact_2017',
    profile: 'msk_impact_2017_mutations',
    sampleList: 'msk_impact_2017_all',
    label: 'MSK-IMPACT (Zehir et al. 2017)',
    caveat:
      'targeted panel, clinical referral cohort of mostly advanced cancers; ' +
      'enriched for sequenced genes and for aggressive disease',
  },
});

export async function geneId(symbol) {
  const { data } = await getURL(`${API}/genes/${encodeURIComponent(symbol)}`);
  if (!data || !data.entrezGeneId) throw new Error(`cBioPortal has no gene "${symbol}"`);
  return data.entrezGeneId;
}

export async function cohortSize(cohort) {
  try {
    const { data } = await getURL(`${API}/studies/${cohort.studyId}`);
    const n = data?.allSampleCount ?? data?.sampleCount ?? null;
    return Number.isFinite(n) ? n : null;
  } catch { return null; }
}

/** Every mutation of one gene in one cohort, as summary records. */
export async function geneMutations(symbol, cohortKey = 'msk_impact_2017') {
  const cohort = COHORTS[cohortKey];
  if (!cohort) throw new Error(`unknown cohort "${cohortKey}"`);
  const id = await geneId(symbol);
  const url = `${API}/molecular-profiles/${cohort.profile}/mutations` +
    `?sampleListId=${cohort.sampleList}&entrezGeneId=${id}&projection=SUMMARY`;
  const { data } = await getURL(url);
  if (!Array.isArray(data)) throw new Error('cBioPortal returned an unexpected shape');
  return { mutations: data, cohort, entrezGeneId: id };
}

/**
 * Tally mutations by protein change and by residue.
 * Distinct samples are counted, not rows, so one sample reported twice does
 * not inflate the count.
 */
export function tally(mutations) {
  const byChange = new Map();
  const byResidue = new Map();
  for (const m of mutations) {
    const change = m.proteinChange || null;
    const pos = Number(m.proteinPosStart);
    const sample = m.uniqueSampleKey || m.sampleId;
    if (change) {
      if (!byChange.has(change)) byChange.set(change, new Set());
      byChange.get(change).add(sample);
    }
    if (Number.isFinite(pos)) {
      if (!byResidue.has(pos)) byResidue.set(pos, new Set());
      byResidue.get(pos).add(sample);
    }
  }
  const changeCounts = [...byChange.entries()]
    .map(([change, s]) => ({ change, samples: s.size })).sort((a, b) => b.samples - a.samples);
  const residueCounts = [...byResidue.entries()]
    .map(([position, s]) => ({ position, samples: s.size })).sort((a, b) => b.samples - a.samples);
  return { changeCounts, residueCounts };
}

/**
 * Recurrence report for one substitution.
 * @param {Object} t          output of tally()
 * @param {Object} change     { position, from, to }
 * @param {Object} cohort
 * @param {number|null} n     cohort size, for a denominator
 */
export function recurrence(t, change, cohort, n) {
  if (!change?.position) return unavailable('no protein position to count');
  const key = `${change.from}${change.position}${change.to}`;
  const exact = t.changeCounts.find((c) => c.change === key)?.samples || 0;
  const atResidue = t.residueCounts.find((r) => r.position === change.position)?.samples || 0;
  const rank = t.residueCounts.findIndex((r) => r.position === change.position) + 1;
  const topResidue = t.residueCounts[0] || null;
  const pct = n ? (atResidue / n) * 100 : null;

  return annotated(
    {
      exactChange: key, exactSamples: exact, residueSamples: atResidue,
      residueRank: rank || null, mutatedResidues: t.residueCounts.length,
      cohortSize: n, percentOfCohort: pct,
      topResidue: topResidue ? { position: topResidue.position, samples: topResidue.samples } : null,
      otherChangesHere: t.changeCounts
        .filter((c) => c.change !== key && c.change.match(/\d+/)?.[0] === String(change.position))
        .slice(0, 8),
    },
    {
      source: `cBioPortal — ${cohort.label}`,
      method:
        `distinct samples carrying a mutation at residue ${change.position}` +
        (n ? ` out of ${n.toLocaleString()} sequenced` : '') +
        `; counts come from one cohort, not from a population`,
      detail: {
        cohortCaveat: cohort.caveat,
        interpretation: describe(exact, atResidue, rank, n),
        warning:
          'Recurrence is not causation. A frequently mutated residue may still ' +
          'be a passenger in hypermutated tumours, and absence here may only ' +
          'mean the gene or cancer type is under-represented in this cohort.',
      },
    }
  );
}

function describe(exact, atResidue, rank, n) {
  if (atResidue === 0) {
    return 'not observed at this residue in this cohort; that is an absence in ' +
      'one targeted panel, not evidence the change does not occur';
  }
  const pct = n ? ((atResidue / n) * 100).toFixed(2) + '% of the cohort' : `${atResidue} samples`;
  const rankTxt = rank === 1 ? 'the most frequently mutated residue of this gene in the cohort'
    : rank <= 5 ? `among the ${rank} most frequently mutated residues of this gene here`
    : `ranked ${rank} among mutated residues of this gene here`;
  const exactTxt = exact === atResidue
    ? 'every one of them is this exact substitution'
    : `${exact} of them are this exact substitution`;
  return `${atResidue} sample(s), ${pct}; ${rankTxt}; ${exactTxt}`;
}

/** Top mutated residues, for context around the one asked about. */
export function hotspots(t, limit = 8) {
  return computed(t.residueCounts.slice(0, limit), {
    source: 'cBioPortal mutation records for this gene',
    method: 'distinct samples per residue, highest first',
  });
}
