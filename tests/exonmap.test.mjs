/**
 * exonmap.test.mjs — naming the exon a coordinate concerns.
 *
 * Run against the committed cache, so the exon numbering asserted here is
 * the numbering the application uses, not a fixture's.
 */
import { readFileSync } from 'node:fs';
import { describe, it, eq, ok } from './harness.mjs';
import { transcriptFromRecord } from '../src/data/genecache.js';
import { intronToExons, siteForPosition, describeSite } from '../src/core/exonmap.js';

const load = (sym) => {
  const b = transcriptFromRecord(JSON.parse(readFileSync(`data/genes/${sym}.json`, 'utf8')));
  return b.tx || b;
};
const exonsOf = (tx) => tx.structure().filter((e) => e.cdnaStart != null);

describe('An intron names its flanking exons', () => {
  it('names the two exons an ordinary intron lies between', () => {
    const tx = load('MAPT');
    const ex = exonsOf(tx).sort((a, b) => a.genomicStart - b.genomicStart);
    const i = ex.findIndex((e) => e.number === 10);
    const r = intronToExons(tx, ex[i].genomicEnd + 1, ex[i + 1].genomicStart - 1);
    eq(r.upstream, 10); eq(r.downstream, 11);
    eq(r.skipped.length, 0);
    ok(r.exact, 'a boundary taken from the model itself should match exactly');
  });

  it('names the exon a skipping junction leaves out', () => {
    // MAPT exon 10 skipping is the 3R/4R tau event: exon 9 joined to exon 11.
    const tx = load('MAPT');
    const ex = exonsOf(tx);
    const e9 = ex.find((e) => e.number === 9), e11 = ex.find((e) => e.number === 11);
    const r = intronToExons(tx, e9.genomicEnd + 1, e11.genomicStart - 1);
    eq(r.upstream, 9); eq(r.downstream, 11);
    eq(r.skipped.join(','), '10');
  });

  it('names CD33 exon 2 skipping', () => {
    const tx = load('CD33');
    const ex = exonsOf(tx);
    const e1 = ex.find((e) => e.number === 1), e3 = ex.find((e) => e.number === 3);
    const r = intronToExons(tx, e1.genomicEnd + 1, e3.genomicStart - 1);
    eq(r.skipped.join(','), '2');
  });

  it('refuses an intron that does not match this transcript', () => {
    // Shifted far enough that no boundary is within tolerance: better to
    // return nothing than to name the nearest exon and look authoritative.
    const tx = load('MAPT');
    const ex = exonsOf(tx);
    const r = intronToExons(tx, ex[0].genomicEnd + 5000, ex[1].genomicStart + 5000);
    eq(r.upstream, null); eq(r.downstream, null); eq(r.exact, false);
  });
});

describe('An offset names the splice site it concerns', () => {
  it('names the donor of MAPT exon 10', () => {
    const tx = load('MAPT');
    const donor = exonsOf(tx).find((e) => e.number === 10).genomicEnd;
    const s = siteForPosition(tx, donor);
    eq(s.exonNumber, 10); eq(s.kind, 'donor'); eq(s.distance, 0);
    eq(describeSite(s), 'the donor of exon 10');
  });

  it('measures the distance to a nearby site', () => {
    // rs12459419 sits 3 nt from the CD33 exon 2 acceptor -- outside the PWM
    // window, but this names it anyway, which is the point.
    const tx = load('CD33');
    const s = siteForPosition(tx, 51225221);
    eq(s.exonNumber, 2); eq(s.kind, 'acceptor'); eq(s.distance, 3);
    eq(describeSite(s), '3 nt from the acceptor of exon 2');
  });

  it('names nothing when no site is close', () => {
    const tx = load('CD33');
    eq(siteForPosition(tx, 51225221 + 5000), null);
    eq(describeSite(null), null);
  });

  it('gives the first exon no acceptor and the last no donor', () => {
    const tx = load('MAPT');
    const ex = exonsOf(tx);
    const first = ex[0], last = ex[ex.length - 1];
    const a = siteForPosition(tx, tx.strand === 1 ? first.genomicStart : first.genomicEnd);
    ok(!a || a.exonNumber !== first.number || a.kind !== 'acceptor',
      'a transcript does not begin with an acceptor');
    const d = siteForPosition(tx, tx.strand === 1 ? last.genomicEnd : last.genomicStart);
    ok(!d || d.exonNumber !== last.number || d.kind !== 'donor',
      'a transcript does not end with a donor');
  });
});
