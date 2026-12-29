/**
 * exonmap.js — turn a coordinate into the exon it concerns.
 *
 * Every splicing resource names its effect differently: GTEx names an intron
 * (LeafCutter quantifies intron excision), SpliceAI-style tables name an
 * offset in nucleotides from the variant, and a paper names an exon. The
 * reader wants the last of these. These functions convert the first two into
 * it, against the transcript model already loaded, so no resource has to be
 * trusted for exon numbering and all of them end up speaking the same way.
 *
 * Exon numbers are transcript order, as tx.structure() gives them, so they
 * match what the rest of the report says.
 */

const exonsOf = (tx) => tx.structure().filter((e) => e.cdnaStart != null);

/**
 * The exons flanking an excised intron, and any exon the intron skips over.
 *
 * @param {object} tx
 * @param {number} start first excised base (1-based genomic)
 * @param {number} end   last excised base
 * @param {{tolerance?: number}} [opts] slack for a boundary that differs by a
 *   base or two between annotation sources. Default 2; a resource whose
 *   coordinates are off by more than that is not describing this transcript,
 *   and null is returned rather than the nearest exon.
 * @returns {{upstream:number|null, downstream:number|null, skipped:number[],
 *            exact:boolean}}
 */
export function intronToExons(tx, start, end, { tolerance = 2 } = {}) {
  const ex = exonsOf(tx);
  const plus = tx.strand === 1;
  // In transcript orientation the intron runs from the upstream exon's 3'
  // end to the downstream exon's 5' start; on the minus strand those are the
  // genomic start and end respectively.
  const upEdge = plus ? start - 1 : end + 1;
  const dnEdge = plus ? end + 1 : start - 1;
  const near = (a, b) => Math.abs(a - b) <= tolerance;

  let upstream = null, downstream = null, exact = true;
  for (const e of ex) {
    const e3 = plus ? e.genomicEnd : e.genomicStart;
    const e5 = plus ? e.genomicStart : e.genomicEnd;
    if (near(e3, upEdge)) { upstream = e.number; if (e3 !== upEdge) exact = false; }
    if (near(e5, dnEdge)) { downstream = e.number; if (e5 !== dnEdge) exact = false; }
  }
  const skipped = [];
  if (upstream != null && downstream != null) {
    for (let n = Math.min(upstream, downstream) + 1; n < Math.max(upstream, downstream); n++) {
      skipped.push(n);
    }
  }
  return { upstream, downstream, skipped, exact: upstream != null && downstream != null && exact };
}

/**
 * The splice site at or nearest a genomic position.
 *
 * Used to turn a delta-position offset (SpliceAI's DP_*, which is relative to
 * the variant) into "the donor of exon 10". Returns null beyond `within`
 * rather than naming a distant exon, because a site 400 nt away is not the
 * one the score is about.
 *
 * @returns {{exonNumber:number, kind:'donor'|'acceptor', genomic:number,
 *            distance:number}|null}
 */
export function siteForPosition(tx, pos, { within = 50 } = {}) {
  const ex = exonsOf(tx);
  const plus = tx.strand === 1;
  let best = null;
  for (const e of ex) {
    const donor = plus ? e.genomicEnd : e.genomicStart;
    const acceptor = plus ? e.genomicStart : e.genomicEnd;
    for (const [genomic, kind] of [[donor, 'donor'], [acceptor, 'acceptor']]) {
      // The first exon has no acceptor and the last no donor.
      if (kind === 'acceptor' && e.number === ex[0].number) continue;
      if (kind === 'donor' && e.number === ex[ex.length - 1].number) continue;
      const distance = Math.abs(genomic - pos);
      if (distance <= within && (!best || distance < best.distance)) {
        best = { exonNumber: e.number, kind, genomic, distance };
      }
    }
  }
  return best;
}

/** "the donor of exon 10" / "3 nt from the acceptor of exon 2" */
export function describeSite(site) {
  if (!site) return null;
  return site.distance === 0
    ? `the ${site.kind} of exon ${site.exonNumber}`
    : `${site.distance} nt from the ${site.kind} of exon ${site.exonNumber}`;
}
