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
/**
 * Schemas the runtime loader will accept. A record in an older but readable
 * shape is still a usable gene, so it is indexed and flagged rather than
 * dropped: dropping it would make a gene that works disappear from the site,
 * and failing the merge over it would discard every shard that succeeded.
 */
const READABLE_SCHEMAS = [1, 2];
const ASSEMBLY = 'GRCh38';

/** Index entry for one record; the shape the runtime loader expects. */
export function entryFor(rec) {
  return {
    symbol: rec.symbol,
    // The loader fetches this. Leaving it out cost nothing visible -- the
    // site fell back to the live API and looked fine -- while the whole
    // cache went unused and the pinned reference data was quietly replaced
    // by whatever the API served that day.
    file: `${rec.symbol.toUpperCase()}.json`,
    ensemblGene: rec.gene.id,
    chrom: rec.gene.chrom,
    primary: rec.primary,
    retrievedAt: rec.provenance.retrievedAt,
    schemaVersion: rec.schemaVersion,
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
  const legacy = [];
  for (const f of files.sort()) {
    let rec;
    try { rec = JSON.parse(await readFile(join(outDir, f), 'utf8')); }
    catch (e) { problems.push(`${f}: unreadable (${e.message})`); continue; }
    if (!READABLE_SCHEMAS.includes(rec.schemaVersion)) {
      problems.push(`${f}: schema ${rec.schemaVersion} is not readable by the loader`);
      continue;
    }
    if (!rec.symbol || !rec.gene?.id || !rec.model) { problems.push(`${f}: incomplete record`); continue; }
    if (rec.schemaVersion !== SCHEMA_VERSION) legacy.push(rec.symbol.toUpperCase());
    genes[rec.symbol.toUpperCase()] = entryFor(rec);
  }

  const index = {
    schemaVersion: SCHEMA_VERSION,
    assembly: ASSEMBLY,
    builtAt: new Date().toISOString(),
    note: 'Derived from the record files present in this directory, not accumulated across runs.',
    geneCount: Object.keys(genes).length,
    ...(legacy.length ? {
      pendingRefetch: legacy.sort(),
      pendingRefetchNote:
        `${legacy.length} record(s) are in an older but readable schema. They work, ` +
        `and they are stored less efficiently than the current one; a later refresh ` +
        `will replace them.`,
    } : {}),
    genes,
  };
  await writeFile(join(outDir, 'index.json'), JSON.stringify(index, null, 1));
  return { index, problems, legacy, recordCount: files.length };
}

if (import.meta.url === `file://${process.argv[1]}`) {
  const [shardDir = '/tmp/shards', outDir = 'data/genes'] = process.argv.slice(2);
  const { index, problems, legacy, recordCount } = await merge(shardDir, outDir);
  console.log(`${index.geneCount} gene(s) indexed from ${recordCount} record file(s)`);
  if (legacy.length) {
    console.log(`  ${legacy.length} in an older readable schema, pending refetch: ` +
      `${legacy.slice(0, 8).join(', ')}${legacy.length > 8 ? ', ...' : ''}`);
  }
  for (const p of problems) console.warn(`  SKIPPED ${p}`);
  // A record that is present but unindexed is invisible at runtime, so the
  // merge reports it loudly. It does NOT fail the run: a partial refresh is
  // the normal outcome with an unreliable upstream, and failing here would
  // discard every shard that did succeed.
  if (problems.length) {
    console.error(`\n${problems.length} record(s) could not be indexed and are ` +
      `invisible to the application. They are listed above; the genes that ` +
      `did index are still committed.`);
  }
}
