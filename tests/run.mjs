/** Test entry point: node tests/run.mjs */
import { report } from './harness.mjs';
const suites = [
  './transcript.test.mjs',
  './hgvs.test.mjs',
  './consequence.test.mjs',
  './splice.test.mjs',
  './spliceproximity.test.mjs',
  './splicetable.test.mjs',
  './cd33.test.mjs',
  './gaps.test.mjs',
  './rnafold.test.mjs',
  './ptm.test.mjs',
  './evidence.test.mjs',
  './apishape.test.mjs',
  './http.test.mjs',
  './genecache.test.mjs',
  './buildcache.test.mjs',
  './mergeshards.test.mjs',
  './evidence2.test.mjs',
  './recurrence.test.mjs',
  './structure.test.mjs',
  './rcsb.test.mjs',
  './esm.test.mjs',
  './exonmap.test.mjs',
  './app.test.mjs',
];
for (const s of suites) {
  try { await import(s); }
  catch (e) {
    if (e.code === 'ERR_MODULE_NOT_FOUND' && String(e.message).includes(s.slice(2))) {
      console.log(`\n(skipping ${s} — not present)`);
    } else { throw e; }
  }
}
await report();
