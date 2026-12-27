/**
 * evidence2.test.mjs — AlphaMissense, curated literature, and the PDB
 * residue filter the 3D viewer uses to mark the mutation site.
 */
import { describe, it, eq, ok } from './harness.mjs';
import { parseTable, lookup, scanPosition, predictedMutantStructure, LICENCE } from '../src/data/alphamissense.js';
import { curatedVariants, indexReferences, searchLinks } from '../src/modules/literature.js';
import { filterResidues } from '../src/ui/render.js';
import { buildConfig, aaChangeOf, DATASETS } from '../src/ui/proteinpaint.js';
import { isUnavailable, Provenance } from '../src/core/evidence.js';

/* Verbatim rows from AF-P15056-F1-aa-substitutions.csv (BRAF). */
const CSV = [
  'protein_variant,am_pathogenicity,am_class',
  'V600A,0.9748,LPath',
  'V600C,0.9884,LPath',
  'V600D,0.9990,LPath',
  'V600E,0.9927,LPath',
  'V600F,0.9642,LPath',
  'V600G,0.9773,LPath',
  'M1A,0.1021,LBen',
  'M1T,0.4500,Amb',
].join('\r\n');

describe('AlphaMissense table', () => {
  const t = parseTable(CSV);

  it('parses every data row and skips the header', () => eq(t.size, 8));

  it('reads the score and class', () => {
    eq(t.get('V600E').score, 0.9927);
    eq(t.get('V600E').cls, 'LPath');
  });

  it('tolerates CRLF line endings, which the real file uses', () =>
    eq(t.get('M1A').cls, 'LBen'));

  it('looks up a substitution as model inference, not as fact', () => {
    const e = lookup(t, { position: 600, from: 'V', to: 'E' });
    eq(e.provenance, Provenance.MODEL_INFERENCE);
    eq(e.value, 0.9927);
    eq(e.detail.classLabel, 'likely pathogenic');
  });

  it('carries the non-commercial licence on every score', () => {
    const e = lookup(t, { position: 600, from: 'V', to: 'E' });
    eq(e.detail.licence, LICENCE);
    ok(LICENCE.includes('non-commercial'));
  });

  it('warns that it is not a clinical determination', () => {
    const e = lookup(t, { position: 600, from: 'V', to: 'E' });
    ok(e.detail.caveat.includes('not a clinical determination'));
    ok(e.detail.caveat.includes('not independent evidence'));
  });

  it('reports an absent substitution as unavailable, explaining the coverage', () => {
    const e = lookup(t, { position: 600, from: 'V', to: 'W' });
    ok(isUnavailable(e));
    ok(e.reason.includes('nonsense, frameshift and indel'));
  });

  it('refuses when there is no substitution to look up', () =>
    ok(isUnavailable(lookup(t, { position: 600, from: 'V' }))));

  it('scans a position, worst first, excluding the wild-type residue', () => {
    const rows = scanPosition(t, 600, 'V');
    eq(rows.length, 6);
    eq(rows[0].to, 'D');
    ok(rows[0].score >= rows[rows.length - 1].score);
    ok(!rows.some((r) => r.to === 'V'));
  });
});

describe('The mutant structure is refused, with the reason', () => {
  const e = predictedMutantStructure();
  it('is unavailable', () => ok(isUnavailable(e)));
  it('explains that MSA-driven predictors barely move for a point mutation', () =>
    ok(e.reason.includes('multiple sequence alignment')));
  it('says plainly that the difference would be noise', () =>
    ok(e.reason.includes('prediction noise')));
});

/* Trimmed from the live UniProt P15056 entry. */
const ENTRY = {
  primaryAccession: 'P15056',
  features: [
    { type: 'Natural variant', location: { start: { value: 600 }, end: { value: 600 } },
      description: 'in a melanoma cell line; requires 2 nucleotide substitutions; dbSNP:rs121913377',
      alternativeSequence: { originalSequence: 'V', alternativeSequences: ['D'] },
      evidences: [{ evidenceCode: 'ECO:0000269', source: 'PubMed', id: '12068308' }] },
    { type: 'Natural variant', location: { start: { value: 600 }, end: { value: 600 } },
      description: 'in CRC; also found in sarcoma, metastatic melanoma; somatic mutation; most common mutation; dbSNP:rs113488022',
      alternativeSequence: { originalSequence: 'V', alternativeSequences: ['E'] },
      evidences: [
        { evidenceCode: 'ECO:0000269', source: 'PubMed', id: '12068308' },
        { evidenceCode: 'ECO:0000269', source: 'PubMed', id: '12198537' },
      ] },
    { type: 'Natural variant', location: { start: { value: 594 }, end: { value: 594 } },
      description: 'in NHL; dbSNP:rs121913338',
      alternativeSequence: { originalSequence: 'D', alternativeSequences: ['G'] },
      evidences: [] },
  ],
  references: [
    { citation: { title: 'Mutations of the BRAF gene in human cancer', journal: 'Nature',
      publicationDate: '2002', authors: ['Davies H'],
      citationCrossReferences: [{ database: 'PubMed', id: '12068308' }, { database: 'DOI', id: '10.1038/nature00766' }] } },
    { citation: { title: 'Mechanism of activation of the RAF-ERK signaling pathway', journal: 'Cell',
      publicationDate: '2002', authors: ['Wan P'],
      citationCrossReferences: [{ database: 'PubMed', id: '12198537' }] } },
  ],
};

describe('Curated variant evidence', () => {
  it('indexes the entry references by PubMed id', () => {
    const m = indexReferences(ENTRY);
    eq(m.size, 2);
    eq(m.get('12068308').journal, 'Nature');
    ok(m.get('12068308').url.includes('12068308'));
  });

  it('finds the curated records at the substituted residue', () => {
    const e = curatedVariants(ENTRY, { position: 600, from: 'V', to: 'E' });
    eq(e.provenance, Provenance.ANNOTATED);
    eq(e.value.length, 2);
  });

  it('puts the exact substitution first and flags it', () => {
    const e = curatedVariants(ENTRY, { position: 600, from: 'V', to: 'E' });
    eq(e.value[0].isThisVariant, true);
    eq(e.value[0].to, ['E']);
    ok(e.detail.exactMatch);
  });

  it('resolves citations to real titles rather than bare ids', () => {
    const e = curatedVariants(ENTRY, { position: 600, from: 'V', to: 'E' });
    const cites = e.value[0].citations;
    eq(cites.length, 2);
    ok(cites.some((c) => c.title && c.title.includes('BRAF')));
  });

  it('extracts the dbSNP identifier when curators recorded one', () => {
    const e = curatedVariants(ENTRY, { position: 600, from: 'V', to: 'E' });
    eq(e.value[0].dbSnp, 'rs113488022');
  });

  it('says so when the residue is curated but the substitution is not', () => {
    const e = curatedVariants(ENTRY, { position: 600, from: 'V', to: 'K' });
    eq(e.detail.exactMatch, false);
    ok(e.detail.interpretation.includes('not for the substitution requested'));
  });

  it('distinguishes absent curation from absent literature', () => {
    const e = curatedVariants(ENTRY, { position: 123, from: 'A', to: 'T' });
    ok(isUnavailable(e));
    ok(e.reason.includes('absence of curation'));
  });

  it('does not reach to other residues unless asked', () => {
    const e = curatedVariants(ENTRY, { position: 594, from: 'D', to: 'G' });
    eq(e.value.length, 1);
    eq(e.value[0].position, 594);
  });

  it('offers search links as links, not as results', () => {
    const e = searchLinks('BRAF', { position: 600, from: 'V', to: 'E' });
    const names = e.value.map((l) => l.name);
    ok(names.includes('PubMed') && names.includes('ClinVar'));
    ok(e.method.includes('not results'));
  });
});

describe('Marking the mutation site in the viewer', () => {
  const pdb = [
    'ATOM      1  N   VAL A 600      10.000  0.000  0.000  1.00 49.06',
    'ATOM      2  CA  VAL A 600      11.000  0.000  0.000  1.00 49.06',
    'ATOM      3  CA  THR A 599       4.000  0.000  0.000  1.00 55.00',
    'ATOM      4  CA  LYS A 601      14.000  0.000  0.000  1.00 50.00',
    'HETATM    5  O   HOH A 900      99.000  0.000  0.000  1.00  0.00',
  ].join('\n');

  it('keeps only the requested residue', () => {
    const out = filterResidues(pdb, [600]);
    eq(out.split('\n').filter((l) => l.startsWith('ATOM')).length, 2);
    ok(out.includes('VAL A 600'));
    ok(!out.includes('THR A 599'));
  });

  it('keeps several residues for the contact shell', () => {
    const out = filterResidues(pdb, [599, 601]);
    ok(out.includes('THR A 599') && out.includes('LYS A 601'));
    ok(!out.includes('VAL A 600'));
  });

  it('terminates the fragment so it parses as a PDB', () =>
    ok(filterResidues(pdb, [600]).trimEnd().endsWith('END')));

  it('returns null when nothing matches, rather than an empty structure', () =>
    eq(filterResidues(pdb, [1234]), null));

  it('can restrict to one chain', () => {
    eq(filterResidues(pdb, [600], { chain: 'B' }), null);
    ok(filterResidues(pdb, [600], { chain: 'A' }));
  });
});

describe('ProteinPaint embed configuration', () => {
  it('builds a GDC mds3 track for the gene', () => {
    const c = buildConfig({ holder: {}, gene: 'BRAF' });
    eq(c.gene, 'BRAF');
    eq(c.genome, 'hg38');
    eq(c.tracks.length, 1);
    eq(c.tracks[0].type, 'mds3');
    eq(c.tracks[0].dslabel, 'GDC');
  });

  it('suppresses ProteinPaint\u2019s own chrome so it sits inside the report', () => {
    const c = buildConfig({ holder: {}, gene: 'BRAF' });
    eq(c.nobox, 1); eq(c.noheader, 1);
  });

  it('passes the amino-acid change through for highlighting', () => {
    const c = buildConfig({ holder: {}, gene: 'BRAF', aaChange: 'V600E' });
    eq(c.hlaachange, 'V600E');
  });

  it('omits the highlight when there is no substitution', () => {
    const c = buildConfig({ holder: {}, gene: 'BRAF' });
    eq('hlaachange' in c, false);
  });

  it('accepts the other offered dataset', () => {
    eq(buildConfig({ holder: {}, gene: 'TP53', dataset: 'ClinVar' }).tracks[0].dslabel, 'ClinVar');
  });

  it('refuses an unknown dataset rather than silently using GDC', () => {
    let threw = false;
    try { buildConfig({ holder: {}, gene: 'BRAF', dataset: 'NOPE' }); } catch { threw = true; }
    ok(threw);
  });

  it('refuses to build without a gene', () => {
    let threw = false;
    try { buildConfig({ holder: {} }); } catch { threw = true; }
    ok(threw);
  });

  it('formats a substitution for the highlight', () =>
    eq(aaChangeOf({ position: 600, from: 'V', to: 'E' }), 'V600E'));

  it('formats a stop as X, which is ProteinPaint\u2019s notation', () =>
    eq(aaChangeOf({ position: 130, from: 'R', to: '*' }), 'R130X'));

  it('returns null when there is nothing to highlight', () => {
    eq(aaChangeOf(null), null);
    eq(aaChangeOf({ position: 5 }), null);
  });

  it('documents each dataset so a reader knows what the counts mean', () => {
    for (const [k, v] of Object.entries(DATASETS)) {
      ok(v.label && v.note, k);
    }
    ok(DATASETS.ClinVar.note.includes('not a cohort frequency'));
  });
});
