import { describe, it, eq, ok } from './harness.mjs';
import {
  loadMotifRules, findMotifs, motifDelta, annotatedSiteImpact, ptmProbability, analysePTM,
} from '../src/modules/ptm.js';
import { isUnavailable, Provenance } from '../src/core/evidence.js';
import { readFileSync } from 'node:fs';

const RULESET = JSON.parse(readFileSync(new URL('../data/motifs.json', import.meta.url)));

describe('Motif rule loading', () => {
  const { accepted, rejected } = loadMotifRules(RULESET);

  it('accepts the shipped cited rules', () => ok(accepted.length >= 3, `got ${accepted.length}`));

  it('requires every accepted rule to carry a citation', () => {
    for (const r of accepted) ok(r.source && r.source.trim().length > 0, r.id);
  });

  it('requires every accepted rule to carry a caveat', () => {
    for (const r of accepted) ok(r.caveat && r.caveat.length > 0, r.id);
  });

  it('refuses an enabled rule with no citation', () => {
    const { accepted: a, rejected: rj } = loadMotifRules({
      rules: [{ id: 'x', enabled: true, name: 'x', pattern: 'S', modification: 'p', caveat: 'c', source: '  ' }],
    });
    eq(a.length, 0);
    ok(rj[0].why.includes('no citation'));
  });

  it('refuses an enabled rule with no caveat', () => {
    const { accepted: a, rejected: rj } = loadMotifRules({
      rules: [{ id: 'x', enabled: true, name: 'x', pattern: 'S', modification: 'p', source: 'cite' }],
    });
    eq(a.length, 0);
    ok(rj[0].why.includes('caveat'));
  });

  it('refuses an invalid regular expression', () => {
    const { rejected: rj } = loadMotifRules({
      rules: [{ id: 'x', enabled: true, name: 'x', pattern: '[', modification: 'p', caveat: 'c', source: 'cite' }],
    });
    ok(rj[0].why.includes('invalid regular expression'));
  });

  it('skips disabled rules without complaint', () => {
    const { rejected: rj } = loadMotifRules({ rules: [{ id: 'x', enabled: false, name: 'x', pattern: 'S' }] });
    ok(rj[0].why.includes('disabled'));
  });
});

describe('N-glycosylation sequon matching', () => {
  const rule = loadMotifRules(RULESET).accepted.find((r) => r.id === 'n_glycosylation_sequon');

  it('matches N-X-S', () => {
    const hits = findMotifs('AANASAA', rule);
    eq(hits.length, 1);
    eq(hits[0].position, 3);
    eq(hits[0].residue, 'N');
  });

  it('matches N-X-T', () => eq(findMotifs('NQT', rule).length, 1));

  it('rejects proline at the X position', () => eq(findMotifs('NPT', rule).length, 0));

  it('does not match N-X-A', () => eq(findMotifs('NQA', rule).length, 0));

  it('finds multiple sequons', () => eq(findMotifs('NASNQT', rule).length, 2));
});

describe('Proline-directed motif matching', () => {
  const rule = loadMotifRules(RULESET).accepted.find((r) => r.id === 'proline_directed_phospho');
  it('matches Ser-Pro', () => {
    const h = findMotifs('AASPAA', rule);
    eq(h.length, 1); eq(h[0].position, 3); eq(h[0].residue, 'S');
  });
  it('matches Thr-Pro', () => eq(findMotifs('TP', rule).length, 1));
  it('does not match Ser-Ala', () => eq(findMotifs('SA', rule).length, 0));
  it('is labelled low specificity', () => eq(rule.specificity, 'low'));
});

describe('Myristoylation glycine requirement', () => {
  const rule = loadMotifRules(RULESET).accepted.find((r) => r.id === 'n_myristoylation_gly2');
  it('matches Met-Gly at the N terminus', () => {
    const h = findMotifs('MGSSKSK', rule);
    eq(h.length, 1); eq(h[0].position, 2); eq(h[0].residue, 'G');
  });
  it('does not match when Gly2 is absent', () => eq(findMotifs('MASSKSK', rule).length, 0));
  it('does not match Met-Gly away from the N terminus', () => eq(findMotifs('AAMGAA', rule).length, 0));
});

describe('Motif gain and loss', () => {
  const rules = loadMotifRules(RULESET).accepted;

  it('reports a lost sequon when the asparagine is substituted', () => {
    const d = motifDelta('AANASAA', 'AAQASAA', rules);
    ok(d.lost.some((e) => e.detail.ruleId === 'n_glycosylation_sequon'));
    eq(d.gained.filter((e) => e.detail.ruleId === 'n_glycosylation_sequon').length, 0);
  });

  it('reports a gained sequon when a threonine is introduced', () => {
    const d = motifDelta('AANAAAA', 'AANATAA', rules);
    ok(d.gained.some((e) => e.detail.ruleId === 'n_glycosylation_sequon'));
  });

  it('reports a lost sequon when proline is introduced at X', () => {
    const d = motifDelta('NQT', 'NPT', rules);
    ok(d.lost.some((e) => e.detail.ruleId === 'n_glycosylation_sequon'));
  });

  it('tags every gain and loss as a motif match, never as a prediction', () => {
    const d = motifDelta('AANASAA', 'AAQASAA', rules);
    for (const e of [...d.gained, ...d.lost]) eq(e.provenance, Provenance.MOTIF_MATCH);
  });

  it('carries the rule citation and caveat on each call', () => {
    const d = motifDelta('AANASAA', 'AAQASAA', rules);
    const e = d.lost.find((x) => x.detail.ruleId === 'n_glycosylation_sequon');
    ok(e.source.includes('Marshall'));
    ok(e.detail.caveat.includes('not imply'));
  });

  it('reports nothing when the peptides are identical', () => {
    const d = motifDelta('AANASAA', 'AANASAA', rules);
    eq(d.gained.length, 0); eq(d.lost.length, 0);
  });
});

describe('Annotated site impact', () => {
  const features = [
    { type: 'MOD_RES', position: 100, description: 'Phosphoserine', evidence: 'ECO:0000269', accession: 'P00000' },
    { type: 'MOD_RES', position: 103, description: 'Phosphothreonine', evidence: 'ECO:0000269' },
    { type: 'CARBOHYD', position: 250, description: 'N-linked (GlcNAc...)' },
  ];

  it('detects a direct hit on an annotated modified residue', () => {
    const r = annotatedSiteImpact(features, { position: 100 }, 'P00000');
    eq(r.provenance, Provenance.ANNOTATED);
    eq(r.value.direct.length, 1);
    ok(r.detail.directHit);
    ok(r.detail.interpretation.includes('removes the annotated residue'));
  });

  it('reports nearby annotated sites when there is no direct hit', () => {
    const r = annotatedSiteImpact(features, { position: 101 }, 'P00000');
    eq(r.value.direct.length, 0);
    eq(r.value.nearby.length, 2);
    ok(r.detail.interpretation.includes('within 5 residues'));
  });

  it('reports no annotated involvement for a distant residue', () => {
    const r = annotatedSiteImpact(features, { position: 500 }, 'P00000');
    eq(r.value.direct.length, 0);
    eq(r.value.nearby.length, 0);
  });

  it('is unavailable when no feature set was loaded', () => {
    ok(isUnavailable(annotatedSiteImpact(null, { position: 1 })));
  });

  it('is unavailable when the record has no modification features', () => {
    const r = annotatedSiteImpact([{ type: 'DOMAIN', position: 10 }], { position: 10 }, 'P1');
    ok(isUnavailable(r));
    ok(r.reason.includes('no annotated modified-residue features'));
  });
});

describe('PTM probability is refused outright', () => {
  it('returns unavailable with the reason and candidate models', () => {
    const r = ptmProbability();
    ok(isUnavailable(r));
    ok(r.reason.includes('no benchmarked PTM site predictor'));
    ok(r.detail.candidateModels.length > 0);
  });

  it('is present in the full report so the gap is visible, not hidden', () => {
    const rules = loadMotifRules(RULESET).accepted;
    const rep = analysePTM({
      wtPeptide: 'AANASAA', mutPeptide: 'AAQASAA',
      change: { position: 3 }, features: null, accession: 'P0', rules,
    });
    ok(isUnavailable(rep.probability));
    ok(isUnavailable(rep.annotatedSites));
    eq(rep.motifSummary.value.lost, 1);
  });
});
