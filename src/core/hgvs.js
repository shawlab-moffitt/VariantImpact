/**
 * hgvs.js — variant input parsing.
 *
 * Accepts the forms a bench scientist actually types, and is explicit about
 * which ones are unambiguous. A protein-level input such as "BRAF V600E"
 * does NOT determine a genomic change (several codons can give the same
 * substitution), so it is parsed as UNDERSPECIFIED and the application must
 * resolve it against a transcript rather than guessing a nucleotide.
 */

import { AA3_TO_1, AA1_TO_3, normalizeDNA } from './seq.js';

export const VariantKind = Object.freeze({
  GENOMIC: 'genomic',            // chr7:g.140753336A>T  |  7-140753336-A-T
  CODING: 'coding',              // c.1799T>A
  PROTEIN: 'protein',            // p.Val600Glu | V600E  (underspecified)
});

const AA1 = 'ACDEFGHIKLMNPQRSTVWY';

function aaTo1(token) {
  if (!token) return null;
  if (token.length === 1) return AA1.includes(token.toUpperCase()) || token === '*'
    ? token.toUpperCase() : null;
  const norm = token[0].toUpperCase() + token.slice(1).toLowerCase();
  return AA3_TO_1[norm] ?? null;
}

/** Normalise chromosome naming: "chr7", "7", "Chr07" -> "7". */
export function normalizeChrom(c) {
  if (!c) return null;
  let s = String(c).trim().replace(/^chr/i, '');
  if (/^0\d$/.test(s)) s = s.replace(/^0/, '');
  if (/^(x|y|m|mt)$/i.test(s)) {
    const u = s.toUpperCase();
    return u === 'MT' ? 'MT' : u === 'M' ? 'MT' : u;
  }
  return s;
}

/**
 * @returns {{kind:string, ...}} parsed descriptor
 * @throws {Error} with .code = 'UNPARSEABLE'
 */
export function parseVariant(input) {
  const raw = String(input || '').trim();
  if (!raw) { const e = new Error('empty variant input'); e.code = 'UNPARSEABLE'; throw e; }
  let s = raw.replace(/\s+/g, ' ');

  // --- combined: "BRAF V600E chr7:g.140753336A>T" -------------------------
  // Reports and papers name a variant both ways at once. The genomic part
  // states the nucleotide, so it is authoritative and the protein part is
  // kept as an assertion to check the result against -- a wrong pairing is
  // then caught instead of being silently resolved to whichever half the
  // parser happened to read.
  let asserted = null;
  {
    const PROT = /(?:^|\s)(?:p\.)?\(?([A-Za-z]{1,3})(\d+)([A-Za-z]{1,3}|\*|=|Ter)\)?(?=\s|$)/;
    const GEN = /(?:chr)?[0-9XYxyMm][0-9TtAa]?[:\s]+(?:g\.)?\d+\s*[ACGTacgt]+\s*>\s*[ACGTacgt]+/;
    const g = s.match(GEN);
    if (g) {
      const rest = (s.slice(0, g.index) + ' ' + s.slice(g.index + g[0].length)).trim();
      const pm = rest.match(PROT);
      if (pm) {
        const from = aaTo1(pm[1]);
        const to = pm[3] === '=' ? from : aaTo1(pm[3] === 'Ter' ? '*' : pm[3]);
        // Only treat it as a protein assertion when both residues decode.
        // "chr7" itself must never be read as a residue.
        if (from && to) {
          asserted = { from, pos: Number(pm[2]), to };
          const geneTok = rest.replace(PROT, ' ').trim().split(' ')[0];
          if (geneTok && /^[A-Za-z][A-Za-z0-9orf.-]*$/.test(geneTok)) asserted.gene = geneTok;
          s = g[0];
        }
      }
    }
  }
  const withAssertion = (d) => (asserted ? { ...d, assertedProtein: asserted } : d);

  // --- genomic: chr7:g.140753336A>T  or  chr7:140753336 A>T ---
  let m = s.match(/^(?:chr)?([0-9XYxyMm][0-9TtAa]?)[:\s]+(?:g\.)?(\d+)\s*([ACGTacgt]+)\s*>\s*([ACGTacgt]+)$/);
  if (m) {
    return withAssertion({
      kind: VariantKind.GENOMIC, raw,
      chrom: normalizeChrom(m[1]), pos: Number(m[2]),
      ref: normalizeDNA(m[3]), alt: normalizeDNA(m[4]),
      underspecified: false,
    });
  }

  // --- genomic dash form: 7-140753336-A-T ---
  m = s.match(/^(?:chr)?([0-9XYxyMm][0-9TtAa]?)-(\d+)-([ACGTacgt]+)-([ACGTacgt]+)$/);
  if (m) {
    return {
      kind: VariantKind.GENOMIC, raw,
      chrom: normalizeChrom(m[1]), pos: Number(m[2]),
      ref: normalizeDNA(m[3]), alt: normalizeDNA(m[4]),
      underspecified: false,
    };
  }

  // --- genomic indel: chr7:g.140753336delAT / insTT / dupA ---
  m = s.match(/^(?:chr)?([0-9XYxyMm][0-9TtAa]?)[:\s]+(?:g\.)?(\d+)(?:_(\d+))?(del|ins|dup)([ACGTacgt]*)$/i);
  if (m) {
    return {
      kind: VariantKind.GENOMIC, raw,
      chrom: normalizeChrom(m[1]), pos: Number(m[2]),
      endPos: m[3] ? Number(m[3]) : Number(m[2]),
      op: m[4].toLowerCase(), opSeq: normalizeDNA(m[5] || ''),
      ref: null, alt: null,
      underspecified: false,
      needsReferenceToResolve: true,
    };
  }

  // --- coding: c.1799T>A  (optionally prefixed by transcript) ---
  m = s.match(/^(?:([A-Za-z0-9_.]+)\s*[:(]?\s*)?c\.(\d+)([+-]\d+)?\s*([ACGTacgt]+)\s*>\s*([ACGTacgt]+)\)?$/);
  if (m) {
    return {
      kind: VariantKind.CODING, raw,
      transcript: m[1] || null,
      cdsPos: Number(m[2]),
      intronOffset: m[3] ? Number(m[3]) : 0,
      ref: normalizeDNA(m[4]), alt: normalizeDNA(m[5]),
      underspecified: false,
    };
  }

  // --- protein: p.Val600Glu | p.V600E | BRAF V600E | V600E ---
  m = s.match(/^(?:([A-Za-z0-9orf.-]+)\s+)?(?:p\.)?\(?([A-Za-z]{1,3})(\d+)([A-Za-z]{1,3}|\*|=)\)?$/);
  if (m) {
    const from = aaTo1(m[2]);
    const toTok = m[4] === '*' || m[4] === '=' ? m[4] : aaTo1(m[4]);
    if (from && toTok) {
      return {
        kind: VariantKind.PROTEIN, raw,
        gene: m[1] ? m[1].toUpperCase() : null,
        from, pos: Number(m[3]),
        to: toTok === '=' ? from : toTok,
        synonymousRequested: toTok === '=',
        // A protein change maps to several possible nucleotide changes.
        underspecified: true,
        underspecifiedReason:
          'A protein substitution does not determine the nucleotide change; ' +
          'it must be resolved against the transcript codon.',
      };
    }
  }

  // --- protein frameshift / nonsense shorthand: p.Arg130Ter, R130* ---
  m = s.match(/^(?:([A-Za-z0-9orf.-]+)\s+)?(?:p\.)?([A-Za-z]{1,3})(\d+)(Ter|\*|fs\*?\d*)$/i);
  if (m) {
    const from = aaTo1(m[2]);
    if (from) {
      const tail = m[4].toLowerCase();
      return {
        kind: VariantKind.PROTEIN, raw,
        gene: m[1] ? m[1].toUpperCase() : null,
        from, pos: Number(m[3]),
        to: tail.startsWith('fs') ? null : '*',
        frameshift: tail.startsWith('fs'),
        underspecified: true,
        underspecifiedReason:
          'A protein-level truncation does not determine the nucleotide change.',
      };
    }
  }

  const e = new Error(
    `could not parse "${raw}". Accepted: chr7:g.140753336A>T, ` +
    `7-140753336-A-T, c.1799T>A, p.Val600Glu, BRAF V600E`
  );
  e.code = 'UNPARSEABLE';
  throw e;
}

/** Canonical 3-letter protein descriptor for display. */
export function formatProteinChange(from1, pos, to1) {
  const f = AA1_TO_3[from1] ?? from1;
  const t = to1 === '*' ? 'Ter' : (AA1_TO_3[to1] ?? to1);
  return `p.${f}${pos}${t}`;
}

/**
 * Which nucleotide changes in a codon produce a given amino-acid substitution.
 * Used to resolve an underspecified protein input against the real codon
 * rather than inventing one.
 */
export function codonRoutesTo(wtCodon, targetAA, codonTable) {
  const routes = [];
  const bases = ['A', 'C', 'G', 'T'];
  for (let i = 0; i < 3; i++) {
    for (const b of bases) {
      if (b === wtCodon[i]) continue;
      const mut = wtCodon.slice(0, i) + b + wtCodon.slice(i + 1);
      if (codonTable[mut] === targetAA) {
        routes.push({ codonPos: i + 1, ref: wtCodon[i], alt: b, mutCodon: mut });
      }
    }
  }
  return routes;
}
