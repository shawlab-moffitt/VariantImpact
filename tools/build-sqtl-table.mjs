/**
 * build-sqtl-table.mjs — GTEx sQTL significant pairs into a per-gene lookup.
 *
 *   node tools/build-sqtl-table.mjs --inspect <gtex-dir>
 *   node tools/build-sqtl-table.mjs <gtex-dir> <out-dir>
 *
 * An sQTL is an ASSOCIATION in a population, not a demonstration that this
 * variant causes the splicing change: linkage disequilibrium means the lead
 * variant frequently is not the causal one. Everything this writes is
 * therefore phrased as association, and the application must not promote it
 * to causation. GTEx is also population-scale, so these are common variants;
 * a rare or novel variant will be absent, and absence is not reassurance.
 *
 * Each sQTL is resolved to the exons its intron lies between, and to any
 * exon the junction skips, using src/core/exonmap.js against the cached
 * transcript. The resource names an intron; the reader wants an exon.
 *
 * Run --inspect first. The column names and the variant_id format are read
 * from each file's own header rather than assumed, and --inspect prints what
 * it found so a format change is diagnosed instead of silently mis-parsed.
 */
import { readFileSync, writeFileSync, readdirSync, mkdirSync, createReadStream, statSync } from 'node:fs';
import { createGunzip } from 'node:zlib';
import { createInterface } from 'node:readline';
import { join, basename } from 'node:path';
import { transcriptFromRecord } from '../src/data/genecache.js';
import { intronToExons } from '../src/core/exonmap.js';

/** chr1_917640_G_A_b38 -> {chrom:'chr1', pos:917640, ref:'G', alt:'A', build:'b38'} */
export function parseVariantId(id) {
  const p = String(id).split('_');
  if (p.length < 4) return null;
  const pos = Number(p[1]);
  if (!Number.isFinite(pos)) return null;
  return { chrom: p[0], pos, ref: p[2], alt: p[3], build: p[4] || null };
}

/** chr17:46010310:46010402:clu_123:ENSG00000186868.15 -> intron + gene */
export function parsePhenotypeId(id) {
  const p = String(id).split(':');
  if (p.length < 4) return { raw: id, chrom: null, start: null, end: null, cluster: null, gene: null };
  return {
    raw: id, chrom: p[0], start: Number(p[1]), end: Number(p[2]),
    cluster: p[3], gene: (p[4] || '').split('.')[0] || null,
  };
}

const tissueOf = (file) =>
  basename(file).replace(/\.v8.*$/, '').replace(/\.(sqtl_)?signif.*$/, '').replace(/_/g, ' ');

async function* lines(path) {
  const rl = createInterface({
    input: path.endsWith('.gz') ? createReadStream(path).pipe(createGunzip()) : createReadStream(path),
    crlfDelay: Infinity,
  });
  for await (const l of rl) yield l;
}

/** Report what the download actually contains, before committing to a parse. */
export async function inspect(dir) {
  const files = readdirSync(dir).filter((f) => /\.txt(\.gz)?$/.test(f));
  console.log(`${files.length} text file(s) in ${dir}\n`);
  for (const f of files.slice(0, 4)) {
    const path = join(dir, f);
    console.log(`--- ${f}  (${(statSync(path).size / 1e6).toFixed(1)} MB)`);
    let n = 0;
    for await (const line of lines(path)) {
      console.log(n === 0 ? `    header: ${line.split('\t').join(' | ')}`
                          : `    row:    ${line.slice(0, 150)}`);
      if (++n >= 3) break;
    }
    console.log();
  }
  if (files.length > 4) console.log(`(${files.length - 4} more not shown)`);
}

export async function build(dir, outDir, geneDir = 'data/genes') {
  // Ensembl gene id -> symbol, for the genes we cache.
  const idx = JSON.parse(readFileSync(join(geneDir, 'index.json'), 'utf8'));
  const byEnsg = new Map();
  for (const [sym, e] of Object.entries(idx.genes)) {
    if (e.ensemblGene) byEnsg.set(e.ensemblGene, sym);
  }
  if (!byEnsg.size) throw new Error('no ensemblGene ids in the cache index; cannot map sQTLs to genes');

  const files = readdirSync(dir).filter((f) => /signif.*\.txt(\.gz)?$/.test(f));
  if (!files.length) throw new Error(`no *signif*.txt(.gz) files in ${dir} — run --inspect`);

  const perGene = new Map();
  const txCache = new Map();
  const txFor = (sym) => {
    if (!txCache.has(sym)) {
      let tx = null;
      try {
        const b = transcriptFromRecord(JSON.parse(
          readFileSync(join(geneDir, `${sym}.json`), 'utf8')));
        tx = b && (b.tx || b);
      } catch { tx = null; }
      txCache.set(sym, tx);
    }
    return txCache.get(sym);
  };
  let scanned = 0, kept = 0, exonNamed = 0;
  for (const f of files) {
    const tissue = tissueOf(f);
    let cols = null;
    for await (const line of lines(join(dir, f))) {
      if (!cols) {
        cols = Object.fromEntries(line.split('\t').map((c, i) => [c.trim(), i]));
        for (const need of ['phenotype_id', 'variant_id']) {
          if (!(need in cols)) throw new Error(`${f}: header has no "${need}" column — run --inspect`);
        }
        continue;
      }
      scanned++;
      const c = line.split('\t');
      const ph = parsePhenotypeId(c[cols.phenotype_id]);
      const sym = ph.gene && byEnsg.get(ph.gene);
      if (!sym) continue;
      const v = parseVariantId(c[cols.variant_id]);
      if (!v) continue;
      const num = (k) => (cols[k] != null && c[cols[k]] !== '' ? Number(c[cols[k]]) : null);
      if (!perGene.has(sym)) perGene.set(sym, []);
      // Name the exons, so the report can say "skips exon 10" instead of
      // quoting intron coordinates nobody reads.
      let exons = null;
      const tx = txFor(sym);
      if (tx && ph.start != null) {
        const m = intronToExons(tx, ph.start, ph.end);
        if (m.upstream != null || m.downstream != null) {
          exons = { upstream: m.upstream, downstream: m.downstream,
                    skipped: m.skipped, exact: m.exact };
          exonNamed++;
        }
      }
      perGene.get(sym).push({
        pos: v.pos, ref: v.ref, alt: v.alt, chrom: v.chrom,
        tissue,
        intron: ph.start != null ? `${ph.chrom}:${ph.start}-${ph.end}` : ph.raw,
        exons,
        slope: num('slope'), pval: num('pval_nominal'), maf: num('maf'),
      });
      kept++;
    }
  }

  mkdirSync(outDir, { recursive: true });
  const index = {
    schemaVersion: 1, assembly: 'GRCh38', builtAt: new Date().toISOString(),
    source: 'GTEx v8 sQTL significant variant-intron pairs',
    caveat: 'Association in a population, not causation: in linkage disequilibrium the ' +
            'lead variant is often not the causal one. Common variants only; a rare or ' +
            'novel variant is absent from GTEx and its absence here means nothing.',
    tissues: [...new Set([...perGene.values()].flat().map((r) => r.tissue))].sort(),
    genes: {},
  };
  for (const [sym, rows] of [...perGene].sort()) {
    rows.sort((a, b) => a.pos - b.pos || a.tissue.localeCompare(b.tissue));
    writeFileSync(join(outDir, `${sym}.json`), JSON.stringify({
      schemaVersion: 1, symbol: sym, assembly: 'GRCh38',
      caveat: index.caveat, sqtls: rows,
    }));
    index.genes[sym] = {
      file: `${sym}.json`, pairs: rows.length,
      variants: new Set(rows.map((r) => r.pos)).size,
      tissues: new Set(rows.map((r) => r.tissue)).size,
    };
  }
  writeFileSync(join(outDir, 'index.json'), JSON.stringify(index, null, 1));
  return { files: files.length, scanned, kept, exonNamed, genes: perGene.size };
}

if (import.meta.url === `file://${process.argv[1]}`) {
  const args = process.argv.slice(2);
  if (args[0] === '--inspect') {
    inspect(args[1] || 'data/GTEx').catch((e) => { console.error(e.message); process.exit(1); });
  } else {
    build(args[0] || 'data/GTEx', args[1] || 'data/sqtl').then((r) => {
      console.log(`tissue files : ${r.files}`);
      console.log(`rows read    : ${r.scanned.toLocaleString()}`);
      console.log(`pairs kept   : ${r.kept.toLocaleString()} across ${r.genes} genes`);
      console.log(`exons named  : ${r.exonNamed.toLocaleString()}` +
        (r.kept ? ` (${(r.exonNamed / r.kept * 100).toFixed(1)}% of kept pairs)` : ''));
    }).catch((e) => { console.error(e.message); process.exit(1); });
  }
}
