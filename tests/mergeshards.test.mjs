/**
 * mergeshards.test.mjs — combining a sharded build.
 *
 * The failure this guards against cost nothing only because it was caught in
 * a dry run: the merge treated an older-schema record as a fatal problem and
 * exited non-zero, which in CI means the commit step never runs and EVERY
 * shard that succeeded is thrown away. With an unreliable upstream a partial
 * refresh is the normal outcome, so the merge has to keep what worked.
 */
import { describe, itAsync, eq, ok } from './harness.mjs';
import { merge, entryFor } from '../tools/merge-shards.mjs';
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
