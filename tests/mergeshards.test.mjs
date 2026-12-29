/**
 * mergeshards.test.mjs — combining a sharded build.
 *
 * The failure this guards against cost nothing only because it was caught in
 * a dry run: the merge treated an older-schema record as a fatal problem and
 * exited non-zero, which in CI means the commit step never runs and EVERY
 * shard that succeeded is thrown away. With an unreliable upstream a partial
 * refresh is the normal outcome, so the merge has to keep what worked.
 */
import { readFileSync } from 'node:fs';
import { describe, it, itAsync, eq, ok } from './harness.mjs';
import { merge, entryFor } from '../tools/merge-shards.mjs';
import { parseVariantId, parsePhenotypeId } from '../tools/build-sqtl-table.mjs';
import { mkdtemp, mkdir, writeFile, readFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const rec = (symbol, schemaVersion = 2) => ({
  schemaVersion, symbol,
  gene: { id: `ENSG_${symbol}`, chrom: '7' },
  primary: `ENST_${symbol}`,
  provenance: { retrievedAt: '2026-12-27T00:00:00Z' },
  model: {
    proteinLength: 9,
    sequence: { storedNt: 5, segments: [{ start: 1, end: 5, seq: 'ACGTA' }] },
  },
});

async function fixture({ existing = [], shards = {} } = {}) {
  const root = await mkdtemp(join(tmpdir(), 'vi-merge-'));
  const out = join(root, 'genes'), sh = join(root, 'shards');
  await mkdir(out, { recursive: true });
  for (const r of existing) await writeFile(join(out, `${r.symbol}.json`), JSON.stringify(r));
  for (const [name, recs] of Object.entries(shards)) {
    await mkdir(join(sh, name), { recursive: true });
    for (const r of recs) await writeFile(join(sh, name, `${r.symbol}.json`), JSON.stringify(r));
    // Each shard also writes its own partial index, which must not be treated
    // as a gene record.
    await writeFile(join(sh, name, 'index.json'), JSON.stringify({ genes: {} }));
  }
  return { out, sh };
}

describe('Merging shards', () => {
  itAsync('combines records from several shard directories', async () => {
    const { out, sh } = await fixture({
      shards: { 'cache-shard-1': [rec('AAA'), rec('BBB')], 'cache-shard-2': [rec('CCC')] },
    });
    const { index } = await merge(sh, out);
    eq(index.geneCount, 3);
    ok(index.genes.AAA && index.genes.BBB && index.genes.CCC);
  });

  itAsync('does not mistake a shard index.json for a gene record', async () => {
    const { out, sh } = await fixture({ shards: { 'cache-shard-1': [rec('AAA')] } });
    const { index } = await merge(sh, out);
    eq(index.geneCount, 1);
    eq(index.genes.INDEX, undefined);
  });

  itAsync('keeps records already on disk that no shard rebuilt', async () => {
    // This is what makes --only-missing safe: a shard carrying two genes must
    // not erase the other six hundred.
    const { out, sh } = await fixture({
      existing: [rec('OLD1'), rec('OLD2')],
      shards: { 'cache-shard-1': [rec('NEW1')] },
    });
    const { index } = await merge(sh, out);
    eq(index.geneCount, 3);
    ok(index.genes.OLD1 && index.genes.OLD2 && index.genes.NEW1);
  });

  itAsync('indexes an older readable schema instead of dropping the gene', async () => {
    const { out, sh } = await fixture({
      existing: [rec('LEGACY', 1)],
      shards: { 'cache-shard-1': [rec('FRESH', 2)] },
    });
    const { index, problems, legacy } = await merge(sh, out);
    eq(problems.length, 0, 'an older readable record is not a problem');
    eq(index.geneCount, 2, 'the older gene must stay available');
    eq(legacy, ['LEGACY']);
    eq(index.genes.LEGACY.schemaVersion, 1);
    eq(index.genes.FRESH.schemaVersion, 2);
    ok(index.pendingRefetchNote.includes('They work'),
      'the note must say the older records still function');
  });

  itAsync('reports an unusable record without discarding the usable ones', async () => {
    const { out, sh } = await fixture({
      shards: { 'cache-shard-1': [rec('GOOD'), { schemaVersion: 99, symbol: 'FUTURE', gene: { id: 'x', chrom: '1' }, model: {} }] },
    });
    const { index, problems } = await merge(sh, out);
    eq(problems.length, 1);
    ok(problems[0].includes('not readable'));
    eq(index.geneCount, 1, 'the good record must still be indexed');
    ok(index.genes.GOOD);
  });

  itAsync('reports a record it cannot parse at all', async () => {
    const { out, sh } = await fixture({ shards: { 'cache-shard-1': [rec('GOOD')] } });
    await writeFile(join(out, 'BROKEN.json'), '{ not json');
    const { index, problems } = await merge(sh, out);
    ok(problems.some((p) => p.includes('unreadable')));
    ok(index.genes.GOOD, 'one corrupt file must not cost the rest');
  });

  itAsync('writes an index derived from the files, not accumulated', async () => {
    const { out, sh } = await fixture({ shards: { 'cache-shard-1': [rec('AAA')] } });
    await merge(sh, out);
    const written = JSON.parse(await readFile(join(out, 'index.json'), 'utf8'));
    eq(written.geneCount, 1);
    ok(written.note.includes('not accumulated'));
  });

  itAsync('carries the fields the runtime loader reads', async () => {
    const e = entryFor(rec('AAA'));
    for (const k of ['symbol', 'ensemblGene', 'chrom', 'primary', 'retrievedAt', 'hasSequence']) {
      ok(e[k] !== undefined, `entry is missing ${k}`);
    }
    eq(e.hasSequence, true);
    eq(e.storedNt, 5);
  });
});

describe('The index writer matches what the loader reads', () => {
  // The loader fetches `${CACHE_DIR}${entry.file}`. merge-shards once emitted
  // entries without `file`, so every lookup requested ".../undefined", got a
  // 404, and fell back to the live API. Nothing looked broken -- the site
  // worked whenever the API was up -- while the cache went entirely unused
  // and the pinned reference data was replaced by whatever the API served.
  it('emits the field the loader fetches', () => {
    const e = entryFor(rec('braf'));
    ok(e.file, 'entryFor must emit `file`');
    eq(e.file, 'BRAF.json', 'and it must be the name the record is written under');
  });

  it('agrees with the committed index', () => {
    // Guards against the index on disk drifting from the loader's contract.
    const idx = JSON.parse(readFileSync('data/genes/index.json', 'utf8'));
    const names = Object.keys(idx.genes);
    const missing = names.filter((k) => !idx.genes[k].file);
    eq(missing.length, 0,
      `${missing.length} of ${names.length} index entries lack .file ` +
      `(first few: ${missing.slice(0, 5).join(', ')})`);
  });
});

describe('GTEx sQTL identifiers', () => {
  it('parses a GTEx variant id', () => {
    const v = parseVariantId('chr19_51225221_C_T_b38');
    eq(v.chrom, 'chr19'); eq(v.pos, 51225221); eq(v.ref, 'C'); eq(v.alt, 'T'); eq(v.build, 'b38');
  });

  it('refuses an id it cannot parse rather than guessing', () => {
    eq(parseVariantId('rs12459419'), null);
    eq(parseVariantId('chr19_notanumber_C_T'), null);
  });

  it('parses an intron phenotype id and its gene', () => {
    const p = parsePhenotypeId('chr17:46010310:46010402:clu_123:ENSG00000186868.15');
    eq(p.chrom, 'chr17'); eq(p.start, 46010310); eq(p.end, 46010402);
    eq(p.gene, 'ENSG00000186868', 'the version suffix must be stripped for the join');
  });

  it('keeps an unparseable phenotype id intact', () => {
    const p = parsePhenotypeId('something_else');
    eq(p.gene, null); eq(p.raw, 'something_else');
  });
});
