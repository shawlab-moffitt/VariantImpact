import { describe, it, eq, ok, throws } from './harness.mjs';
import { parseVariant, VariantKind, normalizeChrom, formatProteinChange, codonRoutesTo } from '../src/core/hgvs.js';
import { CODON_TABLE } from '../src/core/seq.js';

describe('Variant parsing', () => {
  it('parses canonical genomic HGVS', () => {
    const v = parseVariant('chr7:g.140753336A>T');
    eq(v.kind, VariantKind.GENOMIC);
    eq([v.chrom, v.pos, v.ref, v.alt], ['7', 140753336, 'A', 'T']);
    eq(v.underspecified, false);
  });

  it('parses the dash form used by cBioPortal exports', () => {
    const v = parseVariant('7-140753336-A-T');
    eq([v.chrom, v.pos, v.ref, v.alt], ['7', 140753336, 'A', 'T']);
  });

  it('normalises chromosome naming', () => {
    eq(normalizeChrom('chr07'), '7');
    eq(normalizeChrom('X'), 'X');
    eq(normalizeChrom('chrM'), 'MT');
  });

  it('parses coding HGVS with a transcript prefix', () => {
    const v = parseVariant('ENST00000646891.2:c.1799T>A');
    eq(v.kind, VariantKind.CODING);
    eq([v.transcript, v.cdsPos, v.ref, v.alt], ['ENST00000646891.2', 1799, 'T', 'A']);
  });

  it('parses an intronic coding offset', () => {
    const v = parseVariant('c.1799+5G>T');
    eq([v.cdsPos, v.intronOffset], [1799, 5]);
  });

  it('parses three-letter protein notation', () => {
    const v = parseVariant('p.Val600Glu');
    eq(v.kind, VariantKind.PROTEIN);
    eq([v.from, v.pos, v.to], ['V', 600, 'E']);
  });

  it('parses bare gene + one-letter protein notation', () => {
    const v = parseVariant('BRAF V600E');
    eq([v.gene, v.from, v.pos, v.to], ['BRAF', 'V', 600, 'E']);
  });

  it('marks protein input as underspecified rather than guessing a base', () => {
    const v = parseVariant('BRAF V600E');
    eq(v.underspecified, true);
    ok(v.underspecifiedReason.includes('does not determine'));
  });

  it('parses nonsense shorthand', () => {
    const v = parseVariant('PTEN R130*');
    eq([v.gene, v.from, v.pos, v.to], ['PTEN', 'R', 130, '*']);
  });

  it('parses Ter notation', () => {
    const v = parseVariant('p.Arg130Ter');
    eq(v.to, '*');
  });

  it('parses a genomic deletion needing reference resolution', () => {
    const v = parseVariant('chr10:g.89692905delA');
    eq(v.op, 'del');
    eq(v.needsReferenceToResolve, true);
  });

  it('rejects unparseable input with guidance', () =>
    throws(() => parseVariant('not a variant'), 'could not parse'));

  it('rejects empty input', () => throws(() => parseVariant(''), 'empty'));
});

describe('Protein change formatting', () => {
  it('renders three-letter form', () =>
    eq(formatProteinChange('V', 600, 'E'), 'p.Val600Glu'));
  it('renders a stop as Ter', () =>
    eq(formatProteinChange('R', 130, '*'), 'p.Arg130Ter'));
});

describe('Codon route resolution', () => {
  it('finds every single-base route from a codon to a target residue', () => {
    // GTG (Val) -> Glu requires GAG: a single T>A at codon position 2.
    const routes = codonRoutesTo('GTG', 'E', CODON_TABLE);
    eq(routes.length, 1);
    eq(routes[0], { codonPos: 2, ref: 'T', alt: 'A', mutCodon: 'GAG' });
  });

  it('reports multiple routes when the code allows them', () => {
    // CGT (Arg) -> Gly: GGT via C>G at position 1. Check all are genuine.
    const routes = codonRoutesTo('CGT', 'G', CODON_TABLE);
    ok(routes.length >= 1);
    for (const r of routes) eq(CODON_TABLE[r.mutCodon], 'G');
  });

  it('returns no route when no single substitution suffices', () => {
    // Trp (TGG) -> Pro needs two changes; none should be reported.
    eq(codonRoutesTo('TGG', 'P', CODON_TABLE), []);
  });
});

describe('Protein name beside a genomic change', () => {
  // Reports name a variant both ways at once. The genomic half states the
  // nucleotide, so it decides; the protein half is kept to check against.
  it('takes the nucleotide from the genomic half', () => {
    const p = parseVariant('BRAF V600E chr7:g.140753336A>T');
    eq(p.kind, 'genomic');
    eq(p.pos, 140753336); eq(p.ref, 'A'); eq(p.alt, 'T');
    eq(p.assertedProtein.from, 'V');
    eq(p.assertedProtein.pos, 600);
    eq(p.assertedProtein.to, 'E');
    eq(p.assertedProtein.gene, 'BRAF');
  });

  it('accepts three-letter and p. forms', () => {
    const p = parseVariant('p.Val600Glu chr7:g.140753336A>T');
    eq(p.assertedProtein.from, 'V'); eq(p.assertedProtein.to, 'E');
  });

  it('does not read the chromosome token as a residue', () => {
    // "chr7" must not become an asserted protein change.
    const p = parseVariant('chr7:g.140753336A>T');
    eq(p.assertedProtein, undefined);
  });

  it('leaves a protein-only input protein-level', () => {
    eq(parseVariant('BRAF V600E').kind, 'protein');
  });
});
