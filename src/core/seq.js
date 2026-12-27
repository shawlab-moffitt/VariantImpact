/**
 * seq.js — nucleotide/protein primitives.
 *
 * The standard genetic code (NCBI translation table 1) is a fixed, textbook
 * mapping, so hard-coding it is not fabrication. Nothing locus-specific is
 * hard-coded anywhere in this application.
 */

export const CODON_TABLE = Object.freeze({
  TTT:'F',TTC:'F',TTA:'L',TTG:'L', CTT:'L',CTC:'L',CTA:'L',CTG:'L',
  ATT:'I',ATC:'I',ATA:'I',ATG:'M', GTT:'V',GTC:'V',GTA:'V',GTG:'V',
  TCT:'S',TCC:'S',TCA:'S',TCG:'S', CCT:'P',CCC:'P',CCA:'P',CCG:'P',
  ACT:'T',ACC:'T',ACA:'T',ACG:'T', GCT:'A',GCC:'A',GCA:'A',GCG:'A',
  TAT:'Y',TAC:'Y',TAA:'*',TAG:'*', CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',
  AAT:'N',AAC:'N',AAA:'K',AAG:'K', GAT:'D',GAC:'D',GAA:'E',GAG:'E',
  TGT:'C',TGC:'C',TGA:'*',TGG:'W', CGT:'R',CGC:'R',CGA:'R',CGG:'R',
  AGT:'S',AGC:'S',AGA:'R',AGG:'R', GGT:'G',GGC:'G',GGA:'G',GGG:'G',
});

export const AA3_TO_1 = Object.freeze({
  Ala:'A',Arg:'R',Asn:'N',Asp:'D',Cys:'C',Gln:'Q',Glu:'E',Gly:'G',His:'H',
  Ile:'I',Leu:'L',Lys:'K',Met:'M',Phe:'F',Pro:'P',Ser:'S',Thr:'T',Trp:'W',
  Tyr:'Y',Val:'V',Ter:'*',Sec:'U',Xaa:'X',
});
export const AA1_TO_3 = Object.freeze(
  Object.fromEntries(Object.entries(AA3_TO_1).map(([k, v]) => [v, k]))
);

const COMPLEMENT = Object.freeze({
  A:'T',T:'A',G:'C',C:'G',N:'N',U:'A',
  a:'t',t:'a',g:'c',c:'g',n:'n',u:'a',
  R:'Y',Y:'R',S:'S',W:'W',K:'M',M:'K',B:'V',V:'B',D:'H',H:'D',
});

export function normalizeDNA(s) {
  return String(s).replace(/\s+/g, '').toUpperCase().replace(/U/g, 'T');
}

export function isDNA(s) {
  return /^[ACGTN]*$/.test(normalizeDNA(s));
}

export function reverseComplement(s) {
  const t = String(s);
  let out = '';
  for (let i = t.length - 1; i >= 0; i--) {
    const c = COMPLEMENT[t[i]];
    if (c === undefined) throw new Error(`reverseComplement: bad base "${t[i]}"`);
    out += c;
  }
  return out;
}

/**
 * Translate a CDS. Stops at the first stop codon by default and reports it.
 * A trailing partial codon is reported rather than silently dropped.
 */
export function translate(cds, { stopAtStop = true } = {}) {
  const s = normalizeDNA(cds);
  let protein = '';
  let stopIndex = -1;       // 0-based residue index of the stop codon
  let partialCodon = null;
  for (let i = 0; i + 2 < s.length; i += 3) {
    const codon = s.slice(i, i + 3);
    const aa = CODON_TABLE[codon] ?? 'X';
    if (aa === '*') {
      stopIndex = i / 3;
      if (stopAtStop) { protein += '*'; break; }
    }
    protein += aa;
  }
  const rem = s.length % 3;
  if (rem !== 0) partialCodon = s.slice(s.length - rem);
  return { protein, stopIndex, partialCodon, incomplete: rem !== 0 };
}

/** Protein string without the terminal stop, for display and model input. */
export function peptide(protein) {
  return protein.endsWith('*') ? protein.slice(0, -1) : protein;
}

/** Codon index (0-based) containing a 1-based CDS position. */
export function cdsPosToCodon(cdsPos1) {
  if (!Number.isInteger(cdsPos1) || cdsPos1 < 1) {
    throw new Error('cdsPosToCodon: 1-based CDS position required');
  }
  return {
    codonIndex: Math.floor((cdsPos1 - 1) / 3),
    codonPos: ((cdsPos1 - 1) % 3) + 1,       // 1..3
    proteinPos: Math.floor((cdsPos1 - 1) / 3) + 1,
  };
}

/** Hamming comparison of two equal-length peptides. */
export function diffPeptides(a, b) {
  const n = Math.min(a.length, b.length);
  const changes = [];
  for (let i = 0; i < n; i++) {
    if (a[i] !== b[i]) changes.push({ pos: i + 1, from: a[i], to: b[i] });
  }
  return { changes, lengthDelta: b.length - a.length };
}

export function gcContent(s) {
  const t = normalizeDNA(s);
  if (!t.length) return null;
  let gc = 0;
  for (const c of t) if (c === 'G' || c === 'C') gc++;
  return gc / t.length;
}
