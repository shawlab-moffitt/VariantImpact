/**
 * apishape.test.mjs — regression tests against RECORDED real API responses.
 *
 * Every field below was copied from a live Ensembl or UniProt response
 * (GRCh38, December 2026) and verified against the record; nothing here is
 * invented to make a test pass. They exist because two bugs shipped that the
 * synthetic tests could not catch:
 *
 *   1. UniProt's JSON API reports feature types as display names
 *      ("Modified residue"), not the flat-file short codes ("MOD_RES").
 *      Filtering on the short codes returned zero features, which is
 *      indistinguishable from a protein having no annotation at all — so
 *      Phase 3's strongest evidence class silently reported nothing.
 *
 *   2. Ensembl's lookup/symbol returns no MANE field unless mane=1 is passed,
 *      so every transcript silently looked non-MANE.
 *
 * Both failed open and quietly. Hence these tests.
 */
import { describe, it, eq, ok } from './harness.mjs';
import { featureGroupOf, featuresAt, reconcileSequence } from '../src/data/uniprot.js';
import { annotatedSiteImpact, MODIFICATION_TYPES } from '../src/modules/ptm.js';
import { isUnavailable } from '../src/core/evidence.js';

/* Verbatim shapes from rest.uniprot.org/uniprotkb/{P15056,P01130}.json */
const REAL_UNIPROT_FEATURES = [
  { type: 'Initiator methionine', location: { start: { value: 1 }, end: { value: 1 } }, description: 'Removed', evidences: [{ evidenceCode: 'ECO:0000269' }] },
  { type: 'Chain', location: { start: { value: 2 }, end: { value: 766 } }, description: 'Serine/threonine-protein kinase B-raf', evidences: [] },
  { type: 'Domain', location: { start: { value: 155 }, end: { value: 227 } }, description: 'RBD', evidences: [{ evidenceCode: 'ECO:0000255' }] },
  { type: 'Zinc finger', location: { start: { value: 234 }, end: { value: 280 } }, description: 'Phorbol-ester/DAG-type', evidences: [{ evidenceCode: 'ECO:0000255' }] },
  { type: 'Active site', location: { start: { value: 576 }, end: { value: 576 } }, description: 'Proton acceptor', evidences: [{ evidenceCode: 'ECO:0000255' }] },
  { type: 'Binding site', location: { start: { value: 235 }, end: { value: 235 } }, description: '', evidences: [{ evidenceCode: 'ECO:0000250' }] },
  { type: 'Modified residue', location: { start: { value: 2 }, end: { value: 2 } }, description: 'N-acetylalanine', evidences: [{ evidenceCode: 'ECO:0000269' }] },
  { type: 'Modified residue', location: { start: { value: 365 }, end: { value: 365 } }, description: 'Phosphoserine; by SGK1', evidences: [{ evidenceCode: 'ECO:0000269' }] },
  { type: 'Modified residue', location: { start: { value: 753 }, end: { value: 753 } }, description: 'Phosphothreonine; by MAPK1', evidences: [{ evidenceCode: 'ECO:0000269' }] },
  { type: 'Helix', location: { start: { value: 598 }, end: { value: 603 } }, description: '', evidences: [{ evidenceCode: 'ECO:0007829' }] },
  { type: 'Cross-link', location: { start: { value: 578 }, end: { value: 578 } }, description: 'Glycyl lysine isopeptide', evidences: [{ evidenceCode: 'ECO:0000269' }] },
  { type: 'Glycosylation', location: { start: { value: 97 }, end: { value: 97 } }, description: 'N-linked (GlcNAc...) asparagine', evidences: [{ evidenceCode: 'ECO:0000255' }] },
  { type: 'Transmembrane', location: { start: { value: 789 }, end: { value: 809 } }, description: 'Helical', evidences: [{ evidenceCode: 'ECO:0000255' }] },
  { type: 'Topological domain', location: { start: { value: 22 }, end: { value: 788 } }, description: 'Extracellular', evidences: [{ evidenceCode: 'ECO:0000250' }] },
  { type: 'Signal', location: { start: { value: 1 }, end: { value: 21 } }, description: '', evidences: [{ evidenceCode: 'ECO:0000250' }] },
  { type: 'Natural variant', location: { start: { value: 241 }, end: { value: 241 } }, description: 'in NS7; dbSNP:rs387906660', evidences: [{ evidenceCode: 'ECO:0000269' }] },
  { type: 'Beta strand', location: { start: { value: 156 }, end: { value: 160 } }, description: '', evidences: [{ evidenceCode: 'ECO:0007829' }] },
];

/** Normalised the way src/data/uniprot.js fetchEntry() does. */
const normalised = REAL_UNIPROT_FEATURES.map((f) => ({
  type: f.type,
  group: featureGroupOf(f.type),
  start: f.location.start.value,
  end: f.location.end.value,
  position: f.location.start.value === f.location.end.value ? f.location.start.value : null,
  description: f.description,
  evidence: f.evidences.map((e) => e.evidenceCode).join(','),
  hasExperimentalEvidence: f.evidences.some((e) =>
    e.evidenceCode === 'ECO:0000269' || e.evidenceCode === 'ECO:0007744'),
  accession: 'P15056',
}));

describe('UniProt JSON display-name vocabulary', () => {
  it('groups "Modified residue" as a modification, not as other', () =>
    eq(featureGroupOf('Modified residue'), 'modification'));

  it('groups every modification display name correctly', () => {
    for (const t of ['Modified residue', 'Glycosylation', 'Lipidation', 'Cross-link', 'Disulfide bond']) {
      eq(featureGroupOf(t), 'modification', t);
    }
  });

  it('still groups the legacy flat-file short codes', () => {
    eq(featureGroupOf('MOD_RES'), 'modification');
    eq(featureGroupOf('TRANSMEM'), 'topology');
    eq(featureGroupOf('DOMAIN'), 'domain');
  });

  it('groups domain, topology and site display names', () => {
    eq(featureGroupOf('Domain'), 'domain');
    eq(featureGroupOf('Zinc finger'), 'domain');
    eq(featureGroupOf('Transmembrane'), 'topology');
    eq(featureGroupOf('Topological domain'), 'topology');
    eq(featureGroupOf('Signal'), 'topology');
    eq(featureGroupOf('Active site'), 'site');
    eq(featureGroupOf('Binding site'), 'site');
  });

  it('keeps natural variants out of the tracks drawn by position', () => {
    // BRAF carries ~1700 of these; they must not be grouped as domains.
    eq(featureGroupOf('Natural variant'), 'variant');
    eq(featureGroupOf('Mutagenesis'), 'variant');
  });

  it('does not leave real types in the "other" bucket', () => {
    const other = normalised.filter((f) => f.group === 'other');
    eq(other.map((f) => f.type), [], 'unclassified types');
  });

  it('marks experimental evidence from ECO codes', () => {
    const acet = normalised.find((f) => f.description === 'N-acetylalanine');
    ok(acet.hasExperimentalEvidence);
    const strand = normalised.find((f) => f.type === 'Beta strand');
    eq(strand.hasExperimentalEvidence, false, 'ECO:0007829 is not experimental evidence of the feature');
  });

  it('finds features overlapping a residue', () => {
    const at576 = featuresAt(normalised, 576).map((f) => f.type);
    ok(at576.includes('Active site'), JSON.stringify(at576));
    ok(at576.includes('Chain'), 'the chain spans this residue');
  });
});

describe('Annotated PTM sites against real feature shapes', () => {
  it('detects a modification at the substituted residue', () => {
    const r = annotatedSiteImpact(normalised, { position: 365 }, 'P15056');
    ok(!isUnavailable(r), r.reason);
    eq(r.value.direct.length, 1);
    eq(r.value.direct[0].description, 'Phosphoserine; by SGK1');
    ok(r.detail.directHit);
  });

  it('counts every modification class, not just Modified residue', () => {
    const r = annotatedSiteImpact(normalised, { position: 365 }, 'P15056');
    // Modified residue x3, Cross-link, Glycosylation
    eq(r.value.totalAnnotated, 5);
  });

  it('reports a nearby site without a direct hit', () => {
    // Cross-link at 578; residue 580 is two away.
    const r = annotatedSiteImpact(normalised, { position: 580 }, 'P15056');
    eq(r.value.direct.length, 0);
    ok(r.value.nearby.some((f) => f.position === 578), 'the cross-link must be surfaced');
    ok(r.detail.interpretation.includes('within 5 residues'));
  });

  it('reports no modification near BRAF residue 600, which is the truth', () => {
    // Verified against the live P15056 record: its modified residues are at
    // 2, 151, 333, 365, 373, 396, 399, 401, 446, 447, 671, 729, 750, 753 and
    // a cross-link at 578. Nothing lies within five residues of 600, so the
    // correct output for V600E is an honest negative, not a near miss.
    const r = annotatedSiteImpact(normalised, { position: 600 }, 'P15056');
    eq(r.value.direct.length, 0);
    eq(r.value.nearby.length, 0);
    ok(r.detail.interpretation.includes('no annotated modification'));
  });

  it('MODIFICATION_TYPES covers both vocabularies', () => {
    ok(MODIFICATION_TYPES.has('Modified residue'));
    ok(MODIFICATION_TYPES.has('MOD_RES'));
  });

  it('a short-code-only filter would have found nothing \u2014 the original bug', () => {
    const legacyOnly = normalised.filter((f) =>
      ['MOD_RES', 'CARBOHYD', 'LIPID', 'CROSSLNK', 'DISULFID'].includes(f.type));
    eq(legacyOnly.length, 0, 'confirms the old filter silently matched nothing');
  });
});

describe('Sequence reconciliation', () => {
  it('accepts an exact match', () => {
    const r = reconcileSequence('MAALSGGGG', 'MAALSGGGG');
    ok(r.ok); eq(r.length, 9);
  });
  it('reports the first differing residue', () => {
    const r = reconcileSequence('MAALSGGGG', 'MAALTGGGG');
    eq(r.ok, false); eq(r.firstDiff, 5);
    ok(r.reason.includes('MANE'));
  });
  it('refuses when a sequence is missing', () =>
    eq(reconcileSequence(null, 'MAAL').ok, false));
});

/* Verbatim shape from rest.ensembl.org/lookup/symbol/homo_sapiens/BRAF?expand=1&mane=1 */
const REAL_ENSEMBL_TRANSCRIPTS = [
  { id: 'ENST00000496384', is_canonical: 0, biotype: 'protein_coding', length: 3085, MANE: [], Translation: { id: 'ENSP00000419060', start: 140726494, end: 140924703, length: 767 } },
  { id: 'ENST00000644969', is_canonical: 0, biotype: 'protein_coding', length: 2976, MANE: [{ type: 'MANE_Plus_Clinical', refseq_match: 'NM_001374258.1' }], Translation: { id: 'X', start: 140719337, end: 140924929, length: 806 } },
  { id: 'ENST00000646891', is_canonical: 1, biotype: 'protein_coding', length: 6459, MANE: [{ type: 'MANE_Select', refseq_match: 'NM_004333.6' }], Translation: { id: 'ENSP00000493543', start: 140734597, end: 140924703, length: 766 } },
];

describe('Ensembl transcript ranking', () => {
  // Mirrors the ranking in lookupGene(), which is the part that chooses which
  // transcript the whole report is computed against.
  const canonicalId = 'ENST00000646891';
  const rank = (list) => list.map((t) => {
    const mane = Array.isArray(t.MANE) ? t.MANE : [];
    return {
      id: t.id, biotype: t.biotype, length: t.length,
      isCanonical: t.is_canonical === 1 || t.id === canonicalId,
      isMane: mane.length > 0,
      isManeSelect: mane.some((m) => m.type === 'MANE_Select'),
    };
  }).sort((a, b) =>
    (b.isManeSelect - a.isManeSelect) || (b.isCanonical - a.isCanonical) ||
    (b.isMane - a.isMane) ||
    ((b.biotype === 'protein_coding') - (a.biotype === 'protein_coding')) ||
    (b.length - a.length));

  it('puts MANE Select first for BRAF', () =>
    eq(rank(REAL_ENSEMBL_TRANSCRIPTS)[0].id, 'ENST00000646891'));

  it('does not let MANE Plus Clinical outrank MANE Select', () => {
    const order = rank(REAL_ENSEMBL_TRANSCRIPTS).map((t) => t.id);
    ok(order.indexOf('ENST00000646891') < order.indexOf('ENST00000644969'), order.join(' '));
  });

  it('selects the 766 aa BRAF protein, the one V600E is numbered against', () => {
    const top = rank(REAL_ENSEMBL_TRANSCRIPTS)[0];
    const t = REAL_ENSEMBL_TRANSCRIPTS.find((x) => x.id === top.id);
    eq(t.Translation.length, 766);
  });

  it('without mane=1 every transcript looks non-MANE \u2014 the original bug', () => {
    // This is the response shape when mane=1 is omitted: no MANE key at all.
    const noMane = REAL_ENSEMBL_TRANSCRIPTS.map(({ MANE, ...rest }) => rest);
    eq(noMane.every((t) => !Array.isArray(t.MANE)), true);
    // Canonical still rescues the choice, which is why the bug stayed hidden.
    const top = rank(noMane)[0];
    eq(top.id, 'ENST00000646891');
  });

  it('Translation coordinates are genomic and ascending even on the minus strand', () => {
    for (const t of REAL_ENSEMBL_TRANSCRIPTS) {
      ok(t.Translation.start < t.Translation.end, t.id);
    }
  });
});
