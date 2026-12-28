/**
 * build-rbp-table.mjs — ENCODE eCLIP peaks into a per-gene sparse table.
 *
 *   node tools/build-rbp-table.mjs <eclip-dir> <out-dir>
 *
 * The raw download is ~9 GB and must never be committed. This reduces it to
 * the peaks that fall inside a cached gene's span, which is a few MB.
 *
 * What these peaks are, and are not. ENCODE releases "peaks" for eCLIP, not
 * "IDR thresholded peaks": they are input-normalised per-replicate calls, so
 * column 7 is log2 fold enrichment over the size-matched input and column 8
 * is -log10 p. The stringent set used in the ENCODE RBP paper (fold
 * enrichment >= 8, p <= 0.001, reproducible by IDR across replicates) is an
 * analysis applied on top of these, and only its first two parts can be
 * reproduced here: this download carries one file per experiment, most of
 * them a single biological replicate, so there is no second replicate to run
 * IDR against. Every peak therefore records which replicate it came from,
 * and the application must not present a single-replicate peak as a
 * reproducible one.
 */
import { readFileSync, writeFileSync, readdirSync, mkdirSync, createReadStream } from 'node:fs';
import { createGunzip } from 'node:zlib';
import { createInterface } from 'node:readline';
import { join } from 'node:path';

// The ENCODE RBP paper's thresholds, applied here rather than downloaded.
export const MIN_LOG2FC = 3;      // fold enrichment >= 8
export const MIN_NEGLOG10P = 3;   // p <= 0.001

export function parseMetadata(tsv) {
  const [head, ...lines] = tsv.trim().split('\n');
  const cols = head.split('\t');
  const out = new Map();
  for (const line of lines) {
    const v = line.split('\t');
    const r = Object.fromEntries(cols.map((c, i) => [c, v[i]]));
    if (r['Output type'] !== 'peaks' || r['File format'] !== 'bed narrowPeak') continue;
    if (r['File assembly'] !== 'GRCh38') continue;
    out.set(r['File accession'], {
      accession: r['File accession'],
      experiment: r['Experiment accession'],
      rbp: (r['Experiment target'] || '').replace(/-human$/, ''),
      biosample: r['Biosample term name'],
      biosampleType: r['Biosample type'],
      replicate: r['Biological replicate(s)'],
      assembly: r['File assembly'],
    });
  }
  return out;
}

/** Genes to keep, as chromosome -> sorted list of {symbol, start, end}. */
export function geneSpans(geneDir) {
  const idx = JSON.parse(readFileSync(join(geneDir, 'index.json'), 'utf8'));
  const byChrom = new Map();
  for (const [sym, entry] of Object.entries(idx.genes)) {
    let rec;
    try { rec = JSON.parse(readFileSync(join(geneDir, entry.file || `${sym}.json`), 'utf8')); }
    catch { continue; }
    const g = rec.gene;
    if (!g || g.start == null || g.end == null) continue;
    const c = `chr${g.chrom}`;
    if (!byChrom.has(c)) byChrom.set(c, []);
    byChrom.get(c).push({ symbol: sym, start: g.start, end: g.end, strand: g.strand });
  }
  for (const list of byChrom.values()) list.sort((a, b) => a.start - b.start);
  return byChrom;
}

const overlapping = (list, start, end) =>
  list.filter((g) => g.start <= end && g.end >= start);

export async function build(eclipDir, outDir, geneDir = 'data/genes') {
  const meta = parseMetadata(readFileSync(join(eclipDir, 'metadata.tsv'), 'utf8'));
  const spans = geneSpans(geneDir);
  const perGene = new Map();          // symbol -> peaks[]
  const files = readdirSync(eclipDir).filter((f) => f.endsWith('.bed.gz'));

  let used = 0, skipped = 0, kept = 0, scanned = 0;
  for (const f of files) {
    const acc = f.replace(/\.bed\.gz$/, '');
    const m = meta.get(acc);
    if (!m) { skipped++; continue; }   // a bigBed/bigWig twin, or another assembly
    used++;
    const rl = createInterface({
      input: createReadStream(join(eclipDir, f)).pipe(createGunzip()),
      crlfDelay: Infinity,
    });
    for await (const line of rl) {
      if (!line || line[0] === '#') continue;
      scanned++;
      const c = line.split('\t');
      if (c.length < 8) continue;
      const l2fc = Number(c[6]), nlp = Number(c[7]);
      if (!(l2fc >= MIN_LOG2FC) || !(nlp >= MIN_NEGLOG10P)) continue;
      const list = spans.get(c[0]);
      if (!list) continue;             // scaffold or unplaced contig
      const start = Number(c[1]) + 1;  // BED is 0-based half-open; we use 1-based
      const end = Number(c[2]);
      for (const g of overlapping(list, start, end)) {
        if (!perGene.has(g.symbol)) perGene.set(g.symbol, []);
        perGene.get(g.symbol).push({
          start, end, strand: c[5],
          rbp: m.rbp, cell: m.biosample, rep: m.replicate,
          l2fc: Math.round(l2fc * 100) / 100,
          nlp: Math.round(nlp * 100) / 100,
          file: m.accession,
        });
        kept++;
      }
    }
  }

  mkdirSync(outDir, { recursive: true });
  const index = { schemaVersion: 1, assembly: 'GRCh38', builtAt: new Date().toISOString(),
    source: 'ENCODE eCLIP, Output type "peaks", bed narrowPeak, GRCh38',
    thresholds: { minLog2FoldChange: MIN_LOG2FC, minNegLog10P: MIN_NEGLOG10P,
      note: 'applied here; ENCODE does not release an IDR-thresholded eCLIP peak set, ' +
            'and this download has one file per experiment so IDR cannot be run' },
    experiments: used, genes: {} };
  for (const [sym, peaks] of [...perGene].sort()) {
    peaks.sort((a, b) => a.start - b.start);
    writeFileSync(join(outDir, `${sym}.json`), JSON.stringify({
      schemaVersion: 1, symbol: sym, assembly: 'GRCh38',
      thresholds: index.thresholds, peaks,
    }));
    index.genes[sym] = { file: `${sym}.json`, peaks: peaks.length,
      rbps: [...new Set(peaks.map((p) => p.rbp))].length };
  }
  writeFileSync(join(outDir, 'index.json'), JSON.stringify(index, null, 1));
  return { used, skipped, scanned, kept, genes: perGene.size };
}

if (import.meta.url === `file://${process.argv[1]}`) {
  const [, , eclip = 'data/eCLIP', out = 'data/rbp'] = process.argv;
  build(eclip, out).then((r) => {
    console.log(`peak files used : ${r.used}`);
    console.log(`files skipped   : ${r.skipped}`);
    console.log(`peak lines read : ${r.scanned.toLocaleString()}`);
    console.log(`peaks kept      : ${r.kept.toLocaleString()} across ${r.genes} genes`);
  });
}
