#!/usr/bin/env node
/**
 * merge-shards.mjs — combine the gene records produced by a sharded build.
 *
 *   node tools/merge-shards.mjs /tmp/shards data/genes
 *
 * Sixteen parallel jobs each write some of data/genes/, and each writes its
 * own index.json naming only its own genes. Rather than trying to reconcile
 * sixteen partial indexes, this rebuilds the index FROM THE RECORDS ON DISK.
 * The index is then a statement about files that exist, not an accumulated
 * claim that can drift from them: a record present but unlisted is invisible
 * to the loader, and a record listed but absent is a 404 at runtime, and
 * deriving the list from the directory makes both impossible by construction.
 */
import { readdir, readFile, writeFile, copyFile, mkdir } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { join, basename } from 'node:path';

const SCHEMA_VERSION = 2;
const ASSEMBLY = 'GRCh38';

/** Index entry for one record; the shape the runtime loader expects. */
export function entryFor(rec) {
  return {
    symbol: rec.symbol,
    ensemblGene: rec.gene.id,
    chrom: rec.gene.chrom,
    primary: rec.primary,
    retrievedAt: rec.provenance.retrievedAt,
    hasSequence: !!(rec.model.sequence?.segments?.length || rec.model.locus),
    storedNt: rec.model.sequence?.storedNt ?? rec.model.locus?.seq?.length ?? 0,
    proteinLength: rec.model.proteinLength ?? null,
  };
}

export async function merge(shardDir, outDir) {
  await mkdir(outDir, { recursive: true });

  // Copy every shard's records in. Newer wins when two shards somehow hold
  // the same gene, which should not happen with a stride split but must not
  // silently produce a half-written file if it does.
  if (existsSync(shardDir)) {
    for (const d of await readdir(shardDir, { withFileTypes: true })) {
      const dir = d.isDirectory() ? join(shardDir, d.name) : shardDir;
      for (const f of await readdir(dir)) {
        if (!f.endsWith('.json') || f === 'index.json') continue;
        await copyFile(join(dir, f), join(outDir, basename(f)));
      }
      if (!d.isDirectory()) break;
    }
  }

  const files = (await readdir(outDir)).filter((f) => f.endsWith('.json') && f !== 'index.json');
  const genes = {};
  const problems = [];
  for (const f of files.sort()) {
    let rec;
    try { rec = JSON.parse(await readFile(join(outDir, f), 'utf8')); }
    catch (e) { problems.push(`${f}: unreadable (${e.message})`); continue; }
    if (rec.schemaVersion !== SCHEMA_VERSION) {
      problems.push(`${f}: schema ${rec.schemaVersion}, expected ${SCHEMA_VERSION}`);
      continue;
    }
    if (!rec.symbol || !rec.gene?.id || !rec.model) { problems.push(`${f}: incomplete record`); continue; }
    genes[rec.symbol.toUpperCase()] = entryFor(rec);
  }

  const index = {
    schemaVersion: SCHEMA_VERSION,
    assembly: ASSEMBLY,
    builtAt: new Date().toISOString(),
    note: 'Derived from the record files present in this directory, not accumulated across runs.',
    geneCount: Object.keys(genes).length,
    genes,
  };
  await writeFile(join(outDir, 'index.json'), JSON.stringify(index, null, 1));
  return { index, problems, recordCount: files.length };
}

if (import.meta.url === `file://${process.argv[1]}`) {
  const [shardDir = '/tmp/shards', outDir = 'data/genes'] = process.argv.slice(2);
  const { index, problems, recordCount } = await merge(shardDir, outDir);
  console.log(`${index.geneCount} gene(s) indexed from ${recordCount} record file(s)`);
  for (const p of problems) console.warn(`  skipped ${p}`);
  // A record that exists but is not indexed is invisible at runtime, so the
  // build should fail loudly rather than publish a cache missing genes.
  if (problems.length) {
    console.error(`\n${problems.length} record(s) were not indexed.`);
    process.exit(1);
  }
}
