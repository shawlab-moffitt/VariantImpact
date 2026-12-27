/**
 * ptm.js — Phase 3: post-translational modification assessment.
 *
 * Two strictly separated classes of statement:
 *
 *   1. ANNOTATED — a curated database says this residue carries this
 *      modification. If the variant changes that residue, the loss is a fact
 *      about the annotation, requiring no model at all. This is the strongest
 *      evidence the application can offer and is reported first.
 *
 *   2. MOTIF_MATCH — a published consensus pattern matches (or stops
 *      matching) the sequence. This is NOT a prediction that the residue is
 *      modified. Every rule carries its own citation and caveat, and rules
 *      without a citation are refused.
 *
 * There is deliberately no "PTM probability" output. Producing one would
 * require a benchmarked predictor; none is bundled, so that quantity is
 * reported as unavailable.
 */

import { annotated, motifMatch, computed, unavailable } from '../core/evidence.js';
import { AA1_TO_3 } from '../core/seq.js';

/**
 * Modified-residue feature types, in both UniProt vocabularies: the JSON API
 * returns display names ("Modified residue"), the flat-file format returns
 * short codes ("MOD_RES"). Matching only one of them returns nothing and
 * looks indistinguishable from an unannotated protein.
 */
export const MODIFICATION_TYPES = new Set([
  'Modified residue', 'Glycosylation', 'Lipidation', 'Cross-link', 'Disulfide bond',
  'MOD_RES', 'CARBOHYD', 'LIPID', 'CROSSLNK', 'DISULFID',
]);

/** Load and validate a rule set; refuses any enabled rule lacking a citation. */
export function loadMotifRules(json) {
  if (!json || !Array.isArray(json.rules)) throw new Error('motif rules: missing `rules` array');
  const accepted = [], rejected = [];
  for (const r of json.rules) {
    if (!r.enabled) { rejected.push({ rule: r, why: 'disabled in the rule set' }); continue; }
    if (!r.source || !String(r.source).trim()) {
      rejected.push({ rule: r, why: 'enabled rule has no citation in `source`; refused' });
      continue;
    }
    if (!r.pattern) { rejected.push({ rule: r, why: 'empty pattern' }); continue; }
    let re;
    try { re = new RegExp(r.pattern, 'g'); }
    catch (e) { rejected.push({ rule: r, why: `invalid regular expression: ${e.message}` }); continue; }
    if (!r.caveat) { rejected.push({ rule: r, why: 'rule has no caveat text; refused' }); continue; }
    accepted.push({ ...r, regex: re });
  }
  return { accepted, rejected };
}

/** All matches of a rule in a peptide, as 1-based modified-residue positions. */
export function findMotifs(peptide, rule) {
  const out = [];
  const re = new RegExp(rule.pattern, 'g');
  let m;
  while ((m = re.exec(peptide)) !== null) {
    if (m.index === re.lastIndex) re.lastIndex++;   // zero-width guard
    const off = rule.anchorOffset ?? 0;
    const pos = m.index + off + 1;
    const residue = peptide[pos - 1];
    if (rule.modifiedResidue && !rule.modifiedResidue.includes(residue)) continue;
    out.push({ position: pos, residue, match: m[0], matchStart: m.index + 1 });
  }
  return out;
}

/**
 * Compare motif occupancy between wild-type and mutant peptides.
 * Only differences are reported, and each is tagged with its rule's citation.
 */
export function motifDelta(wtPeptide, mutPeptide, rules) {
  const gained = [], lost = [], unchanged = [];
  for (const rule of rules) {
    const wt = findMotifs(wtPeptide, rule);
    const mu = findMotifs(mutPeptide, rule);
    const wtKeys = new Set(wt.map((x) => `${x.position}:${x.match}`));
    const muKeys = new Set(mu.map((x) => `${x.position}:${x.match}`));

    for (const x of mu) {
      if (!wtKeys.has(`${x.position}:${x.match}`)) {
        gained.push(wrap(rule, x, 'gained'));
      }
    }
    for (const x of wt) {
      if (!muKeys.has(`${x.position}:${x.match}`)) {
        lost.push(wrap(rule, x, 'lost'));
      }
    }
    unchanged.push({ ruleId: rule.id, count: wt.length });
  }
  return { gained, lost, unchanged };
}

function wrap(rule, hit, direction) {
  return motifMatch(
    `${rule.name} ${direction} at ${AA1_TO_3[hit.residue] ?? hit.residue}${hit.position} (${hit.match})`,
    {
      source: rule.source,
      method:
        `regular-expression match of /${rule.pattern}/ against the one-letter ` +
        `peptide; specificity: ${rule.specificity || 'unspecified'}`,
      detail: {
        ruleId: rule.id, direction, position: hit.position, residue: hit.residue,
        match: hit.match, modification: rule.modification, caveat: rule.caveat,
        specificity: rule.specificity,
      },
    }
  );
}

/**
 * Assess annotated modification sites against a protein-level change.
 * `features` is a normalised list from the UniProt client:
 *   [{ type:'MOD_RES', position, description, evidence, accession }]
 */
export function annotatedSiteImpact(features, change, accession) {
  if (!Array.isArray(features)) {
    return unavailable('no annotated feature set was loaded for this protein');
  }
  const mods = features.filter(
    (f) => f.group === 'modification' || MODIFICATION_TYPES.has(f.type)
  );
  if (!mods.length) {
    return unavailable(
      `the loaded record for ${accession || 'this protein'} contains no ` +
      `annotated modified-residue features`
    );
  }
  if (!change || !change.position) {
    return unavailable('no protein-level position to compare against');
  }

  const direct = mods.filter((f) => f.position === change.position);
  const nearby = mods.filter((f) =>
    f.position !== change.position && Math.abs(f.position - change.position) <= 5
  );

  return annotated(
    { direct, nearby, totalAnnotated: mods.length },
    {
      source: `UniProt ${accession || ''} sequence annotation`.trim(),
      method:
        'exact and ±5-residue positional comparison of the substituted residue ' +
        'against annotated modified-residue features',
      detail: {
        directHit: direct.length > 0,
        interpretation: direct.length
          ? `residue ${change.position} carries ${direct.length} annotated ` +
            `modification(s); the substitution removes the annotated residue itself`
          : nearby.length
            ? `no annotated modification at residue ${change.position}; ` +
              `${nearby.length} annotated site(s) lie within 5 residues, where ` +
              `local sequence context may matter`
            : `no annotated modification at or within 5 residues of ${change.position}`,
      },
    }
  );
}

/**
 * The quantity users most want — a PTM probability — is deliberately refused.
 */
export function ptmProbability() {
  return unavailable(
    'no benchmarked PTM site predictor is bundled. Reporting a probability ' +
    'here would require a validated model (e.g. CLASPP or PDeepPP exported to ' +
    'ONNX) together with a benchmark on held-out sites. Motif matches above ' +
    'are pattern matches, not probabilities.',
    { detail: { candidateModels: ['CLASPP (ESM-2 150M, MIT)', 'PDeepPP'] } }
  );
}

/** Full Phase-3 report. */
export function analysePTM({ wtPeptide, mutPeptide, change, features, accession, rules }) {
  const out = {};
  out.annotatedSites = annotatedSiteImpact(features, change, accession);
  if (wtPeptide && mutPeptide && rules && rules.length) {
    const d = motifDelta(wtPeptide, mutPeptide, rules);
    out.motifsGained = d.gained;
    out.motifsLost = d.lost;
    out.motifSummary = computed(
      { gained: d.gained.length, lost: d.lost.length, rulesApplied: rules.length },
      {
        source: 'motif rule set loaded from data/motifs.json',
        method: 'set difference of rule matches between the two peptides',
      }
    );
  } else {
    out.motifsGained = []; out.motifsLost = [];
    out.motifSummary = unavailable('peptides or motif rules unavailable');
  }
  out.probability = ptmProbability();
  return out;
}
