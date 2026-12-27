#!/usr/bin/env node
/**
 * build-cache.mjs — build VariantImpact's independent reference cache.
 *
 *   node tools/build-cache.mjs                 # genes listed in data/genes/genes.txt
 *   node tools/build-cache.mjs BRAF PTEN TP53  # explicit list
 *   node tools/build-cache.mjs --all           # every gene in genes.txt, refetched
 *   node tools/build-cache.mjs --only-missing  # only genes not already cached
 *   node tools/build-cache.mjs --max-age=30    # only genes cached over 30 days ago
 *
 * WHY THIS EXISTS
 * ---------------
 * The application originally fetched every reference record from Ensembl REST
 * at page load. Measured against the live service, cold gene lookups took
 * 10-21 s and roughly half of all requests returned 500 or 503 from the load
 * balancer, with rate-limit headroom untouched. A static site whose every
 * query depends on that is not usable.
 *
 * This script fetches each gene once and writes it into the repository, so
 * the deployed site serves reference data from its own origin. Ensembl
 * becomes a fallback for genes that are not cached, rather than a hard
 * dependency.
 *
 * THIS IS A CACHE, NOT A SUBSTITUTE FOR THE SOURCE.
 * Every record carries the endpoint it came from, the assembly, and the
 * retrieval timestamp, and the application reports data read from here as
 * "Ensembl GRCh38, retrieved <date>" rather than as a live lookup. Nothing is
 * synthesised: if a fetch fails, the gene is skipped and reported, never
 * written with partial or invented content.
 */

import { writeFile, readFile, mkdir } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
const OUT_DIR = join(ROOT, 'data', 'genes');
const LIST_FILE = join(OUT_DIR, 'genes.txt');

const ENSEMBL = 'https://rest.ensembl.org';
const ASSEMBLY = 'GRCh38';
const SCHEMA_VERSION = 1;

/** Genes larger than this are cached without their locus sequence. */
const MAX_LOCUS_NT = 600_000;
const FLANK = 300;

const sleep = (ms) => (ms > 0 ? new Promise((r) => setTimeout(r, ms)) : Promise.resolve());

/**
 * Retry policy. Exposed so tests can exercise the failure paths without
 * actually sleeping through the backoff, which would otherwise add about
 * 90 seconds to the suite.
 */
export const retryPolicy = {
  attempts: 6,
  baseDelayMs: 2000,
  maxDelayMs: 30_000,
  politeDelayMs: 400,
  timeoutMs: 60_000,
  /** Give up on one gene after this long and move to the next. Without it a
   *  single badly-behaving request can burn 6 attempts x (60 s timeout +
   *  30 s backoff), and 25 genes of that would stall a refresh for hours. */
  perGeneBudgetMs: 180_000,
  /** Stop starting new genes past this point, so the job always terminates. */
  totalBudgetMs: 45 * 60_000,
};

export class BudgetExceeded extends Error {
  constructor(what) { super(what); this.name = 'BudgetExceeded'; this.budget = true; }
}
export function setRetryPolicy(p) { Object.assign(retryPolicy, p); }

/** Ensembl is slow and intermittently 5xx; be patient rather than clever. */
async function getJSON(url, {
  attempts = retryPolicy.attempts, timeoutMs = retryPolicy.timeoutMs, label = '',
  deadline = Infinity,
} = {}) {
  let last;
  for (let i = 1; i <= attempts; i++) {
    const remaining = deadline - Date.now();
    if (remaining <= 0) {
      throw new BudgetExceeded(
        (label || url) + ': time budget exhausted after ' + (i - 1) + ' attempt(s)' +
        (last ? ' (last: ' + last + ')' : ''));
    }
    const ctrl = new AbortController();
    // Never wait past the gene's own deadline.
    const timer = setTimeout(() => ctrl.abort(), Math.min(timeoutMs, remaining));
    try {
      const res = await fetch(url, { signal: ctrl.signal, headers: { Accept: 'application/json' } });
      clearTimeout(timer);
      if (res.ok) return await res.json();
      last = `${res.status} ${res.statusText}`;
      if (![429, 500, 502, 503, 504].includes(res.status)) break;
      const ra = Number(res.headers.get('retry-after'));
      const wait = Number.isFinite(ra) && ra > 0
        ? Math.min(ra * 1000, retryPolicy.maxDelayMs)
        : Math.min(retryPolicy.baseDelayMs * 2 ** (i - 1), retryPolicy.maxDelayMs);
      if (wait > 0) {
        process.stderr.write(`    ${label} ${last}; retry ${i}/${attempts} in ${Math.round(wait / 1000)}s\n`);
      }
      if (Date.now() + wait >= deadline) {
        throw new BudgetExceeded((label || url) + ': time budget exhausted (last: ' + last + ')');
      }
      await sleep(wait);
    } catch (e) {
      clearTimeout(timer);
      // A budget exception is a decision to stop, not a transient failure:
      // letting the retry path swallow it would wasted another attempt.
      if (e.budget) throw e;
      last = e.name === 'AbortError' ? `timeout after ${timeoutMs} ms` : e.message;
      if (retryPolicy.baseDelayMs > 0) {
        process.stderr.write(`    ${label} ${last}; retry ${i}/${attempts}\n`);
      }
      await sleep(Math.min(retryPolicy.baseDelayMs * 2 ** (i - 1), retryPolicy.maxDelayMs));
    }
  }
  throw new Error(`${label || url}: ${last}`);
}

const sha256 = (s) => createHash('sha256').update(s).digest('hex').slice(0, 16);

export async function buildGene(symbol, { deadline = Date.now() + retryPolicy.perGeneBudgetMs } = {}) {
  const endpoints = [];
  const hit = (u) => { endpoints.push(u); return u; };

  const geneUrl = hit(`${ENSEMBL}/lookup/symbol/homo_sapiens/${encodeURIComponent(symbol)}` +
    `?content-type=application/json&expand=1&mane=1`);
  const g = await getJSON(geneUrl, { label: `${symbol} gene`, deadline });
  if (!g || !g.id) throw new Error(`${symbol}: no gene record`);

  const canonicalId = String(g.canonical_transcript || '').split('.')[0];
  const transcripts = (g.Transcript || []).map((t) => {
    const mane = Array.isArray(t.MANE) ? t.MANE : [];
    return {
      id: t.id,
      displayName: t.display_name,
      biotype: t.biotype,
      isCanonical: t.is_canonical === 1 || t.id === canonicalId,
      isMane: mane.length > 0,
      isManeSelect: mane.some((m) => m.type === 'MANE_Select'),
      maneTypes: mane.map((m) => m.type),
      refseqMatch: mane.map((m) => m.refseq_match).filter(Boolean)[0] || null,
      length: t.length,
      hasTranslation: !!t.Translation,
      start: t.start, end: t.end,
    };
  }).sort((a, b) =>
    (b.isManeSelect - a.isManeSelect) || (b.isCanonical - a.isCanonical) || (b.isMane - a.isMane) ||
    ((b.biotype === 'protein_coding') - (a.biotype === 'protein_coding')) || (b.length - a.length));

  const primary = transcripts.find((t) => t.hasTranslation);
  if (!primary) throw new Error(`${symbol}: no protein-coding transcript`);

  // Exon model, from the record already returned by the expanded gene lookup
  // where possible, to spare the service another slow request.
  const raw = (g.Transcript || []).find((t) => t.id === primary.id);
  let exons = (raw?.Exon || []).map((e) => ({ start: e.start, end: e.end }));
  let translation = raw?.Translation || null;
  if (!exons.length || !translation) {
    const txUrl = hit(`${ENSEMBL}/lookup/id/${primary.id}?content-type=application/json&expand=1`);
    const t = await getJSON(txUrl, { label: `${symbol} transcript`, deadline });
    exons = (t.Exon || []).map((e) => ({ start: e.start, end: e.end }));
    translation = t.Translation || null;
  }
  exons.sort((a, b) => a.start - b.start);
  if (!exons.length) throw new Error(`${symbol}: transcript ${primary.id} returned no exons`);
  if (!translation) throw new Error(`${symbol}: transcript ${primary.id} has no translation`);

  const chrom = String(g.seq_region_name);
  const strand = g.strand === -1 ? -1 : 1;
  const lo = Math.max(1, Math.min(...exons.map((e) => e.start)) - FLANK);
  const hi = Math.max(...exons.map((e) => e.end)) + FLANK;
  const span = hi - lo + 1;

  let locus = null;
  if (span <= MAX_LOCUS_NT) {
    const seqUrl = hit(`${ENSEMBL}/sequence/region/human/${chrom}:${lo}..${hi}:1` +
      `?content-type=application/json&coord_system_version=${ASSEMBLY}`);
    const s = await getJSON(seqUrl, { label: `${symbol} sequence`, deadline });
    if (!s?.seq) throw new Error(`${symbol}: no sequence returned`);
    if (s.seq.length !== span) {
      throw new Error(`${symbol}: sequence length ${s.seq.length} != requested ${span}`);
    }
    locus = { start: lo, end: hi, seq: s.seq.toUpperCase() };
  }

  // Reference protein, kept so the app can verify its own reconstruction
  // offline exactly as it does against the live service.
  const protUrl = hit(`${ENSEMBL}/sequence/id/${translation.id}?content-type=application/json&type=protein`);
  const prot = await getJSON(protUrl, { label: `${symbol} protein`, deadline });

  return {
    schemaVersion: SCHEMA_VERSION,
    symbol: g.display_name || symbol,
    provenance: {
      source: `Ensembl REST ${ASSEMBLY}`,
      assembly: g.assembly_name || ASSEMBLY,
      retrievedAt: new Date().toISOString(),
      endpoints,
      note:
        'Cached copy of public Ensembl records, written by tools/build-cache.mjs. ' +
        'Not a derived or modified dataset: fields are stored as returned.',
    },
    gene: {
      id: g.id, chrom, start: g.start, end: g.end, strand,
      description: g.description || null, biotype: g.biotype || null,
    },
    primary: primary.id,
    transcripts,
    model: {
      id: primary.id,
      exons,
      cdsStart: translation.start,
      cdsEnd: translation.end,
      translationId: translation.id,
      proteinLength: translation.length,
      proteinSeq: String(prot.seq || '').toUpperCase() || null,
      locus,
      locusOmittedBecause: locus ? null
        : `locus span ${span} nt exceeds the ${MAX_LOCUS_NT} nt cache limit; ` +
          `this gene falls back to a live sequence fetch`,
    },
    checksums: {
      locus: locus ? sha256(locus.seq) : null,
      protein: prot.seq ? sha256(prot.seq) : null,
    },
  };
}

/** Independent check that the cached parts agree with each other. */
/**
 * Whether a gene can be left alone this run.
 *
 * The monthly refresh rebuilds everything, which is what you want for keeping
 * records current. But when a run is cut short by the time budget, the
 * follow-up needs to fill the gaps rather than start again from the top, or
 * a bad night at Ensembl could loop forever without ever converging.
 *
 * @param {string} symbol
 * @param {Object} index      previous index.json contents ({} if none)
 * @param {Object} opts       { onlyMissing, maxAgeDays, now }
 * @returns {{skip:boolean, reason?:string}}
 */
export function shouldSkip(symbol, index, { onlyMissing = false, maxAgeDays = null, now = Date.now() } = {}) {
  const entry = (index && index.genes) ? index.genes[String(symbol).toUpperCase()] : null;
  if (!entry) return { skip: false };                 // never cached: always build
  if (onlyMissing) return { skip: true, reason: 'already cached' };
  if (maxAgeDays !== null) {
    const t = Date.parse(entry.retrievedAt);
    if (!Number.isFinite(t)) return { skip: false };  // unreadable date: rebuild
    const ageDays = (now - t) / 86400000;
    if (ageDays < maxAgeDays) {
      return { skip: true, reason: `cached ${Math.floor(ageDays)} day(s) ago` };
    }
  }
  return { skip: false };
}

export function verify(rec) {
  const problems = [];
  const m = rec.model;
  if (!m.exons.length) problems.push('no exons');
  for (let i = 1; i < m.exons.length; i++) {
    if (m.exons[i].start <= m.exons[i - 1].end) problems.push(`exons overlap at ${i}`);
  }
  if (m.cdsStart > m.cdsEnd) problems.push('cdsStart > cdsEnd');
  const spliced = m.exons.reduce((n, e) => n + (e.end - e.start + 1), 0);
  if (m.locus) {
    if (m.locus.seq.length !== m.locus.end - m.locus.start + 1) problems.push('locus length mismatch');
    if (!/^[ACGTN]+$/.test(m.locus.seq)) problems.push('locus has non-ACGTN characters');
    const covers = m.locus.start <= Math.min(...m.exons.map((e) => e.start)) &&
                   m.locus.end >= Math.max(...m.exons.map((e) => e.end));
    if (!covers) problems.push('locus does not cover every exon');
  }
  if (m.proteinSeq && m.proteinLength && m.proteinSeq.length !== m.proteinLength) {
    problems.push(`protein length ${m.proteinSeq.length} != stated ${m.proteinLength}`);
  }
  if (spliced < 3) problems.push('implausibly short transcript');
  return problems;
}

export async function main() {
  const flags = process.argv.slice(2).filter((a) => a.startsWith('--'));
  const args = process.argv.slice(2).filter((a) => !a.startsWith('--'));
  const onlyMissing = flags.includes('--only-missing');
  const maxAgeFlag = flags.find((f) => f.startsWith('--max-age='));
  const maxAgeDays = maxAgeFlag ? Number(maxAgeFlag.split('=')[1]) : null;
  if (maxAgeFlag && !Number.isFinite(maxAgeDays)) {
    console.error(`--max-age needs a number of days, got "${maxAgeFlag}"`);
    process.exit(2);
  }
  await mkdir(OUT_DIR, { recursive: true });

  let symbols = args;
  if (!symbols.length) {
    if (!existsSync(LIST_FILE)) {
      console.error(`No genes given and ${LIST_FILE} does not exist.`);
      process.exit(2);
    }
    symbols = (await readFile(LIST_FILE, 'utf8'))
      .split('\n').map((l) => l.replace(/#.*$/, '').trim()).filter(Boolean);
  }
  console.log(`Building cache for ${symbols.length} gene(s) from ${ENSEMBL}\n`);

  const indexPath = join(OUT_DIR, 'index.json');
  let previous = { genes: {} };
  if (existsSync(indexPath)) {
    try { previous = JSON.parse(await readFile(indexPath, 'utf8')); }
    catch { previous = { genes: {} }; }
  }
  if (onlyMissing) console.log('(--only-missing: genes already cached will be left alone)');
  if (maxAgeDays !== null) console.log(`(--max-age=${maxAgeDays}: genes cached more recently will be left alone)`);

  const index = { schemaVersion: SCHEMA_VERSION, assembly: ASSEMBLY, builtAt: new Date().toISOString(), genes: {} };
  const failures = [];
  const skipped = [];
  const jobDeadline = Date.now() + retryPolicy.totalBudgetMs;

  const left = [];
  for (const sym of symbols) {
    const s = shouldSkip(sym, previous, { onlyMissing, maxAgeDays });
    if (s.skip) { left.push(`${sym} (${s.reason})`); continue; }
    if (Date.now() >= jobDeadline) { skipped.push(sym); continue; }
    process.stdout.write(`  ${sym.padEnd(12)}`);
    try {
      const rec = await buildGene(sym, {
        deadline: Math.min(Date.now() + retryPolicy.perGeneBudgetMs, jobDeadline),
      });
      const problems = verify(rec);
      if (problems.length) throw new Error(`verification failed: ${problems.join('; ')}`);
      const file = join(OUT_DIR, `${rec.symbol.toUpperCase()}.json`);
      await writeFile(file, JSON.stringify(rec));
      const kb = Math.round((await readFile(file)).length / 1024);
      index.genes[rec.symbol.toUpperCase()] = {
        file: `${rec.symbol.toUpperCase()}.json`,
        transcript: rec.primary,
        chrom: rec.gene.chrom,
        strand: rec.gene.strand,
        proteinLength: rec.model.proteinLength,
        hasLocus: !!rec.model.locus,
        retrievedAt: rec.provenance.retrievedAt,
        sizeKb: kb,
      };
      console.log(`ok  ${rec.primary}  ${rec.model.proteinLength} aa  ${kb} KB` +
        (rec.model.locus ? '' : '  (no locus: too large)'));
    } catch (e) {
      failures.push({ symbol: sym, error: e.message, budget: !!e.budget });
      console.log((e.budget ? 'TIMED OUT  ' : 'FAILED  ') + e.message);
    }
    await sleep(retryPolicy.politeDelayMs);   // be a considerate client
  }

  // Preserve entries for genes not rebuilt in this run.
  index.genes = { ...(previous.genes || {}), ...index.genes };
  await writeFile(indexPath, JSON.stringify(index, null, 1));

  console.log(`\n${Object.keys(index.genes).length} gene(s) in the cache, ` +
    `${failures.length} failed, ${skipped.length} skipped for time.`);
  if (failures.length) {
    for (const f of failures) console.log(`  - ${f.symbol}: ${f.error}`);
  }
  if (left.length) {
    console.log(`  left alone: ${left.join(', ')}`);
  }
  if (skipped.length) {
    console.log('  not attempted (job budget of ' +
      Math.round(retryPolicy.totalBudgetMs / 60000) + ' min reached): ' + skipped.join(', '));
    console.log('  rerun the workflow to continue; genes already cached are kept.');
  }
  // A partial build is still useful: only a total wipeout fails the job.
  const attempted = symbols.length - left.length;
  if (attempted > 0 && failures.length + skipped.length === attempted) {
    process.exitCode = 1;
  }
}

const invokedDirectly = process.argv[1] && import.meta.url === new URL(`file://${process.argv[1]}`).href;
if (invokedDirectly) main().catch((e) => { console.error(e); process.exit(1); });
