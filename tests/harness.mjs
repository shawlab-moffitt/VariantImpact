/** Minimal zero-dependency test harness. Keeps the repo installable-free. */
let passed = 0, failed = 0;
const failures = [];
let suite = '';

export function describe(name, fn) { suite = name; fn(); suite = ''; }

export function it(name, fn) {
  try { fn(); passed++; process.stdout.write('.'); }
  catch (e) {
    failed++; process.stdout.write('F');
    failures.push({ suite, name, error: e });
  }
}

/**
 * Async test. Queued rather than run inline: running them as they are
 * declared would let several interleave, and tests that stub a global
 * (fetch, for instance) would then clobber each other. report() drains the
 * queue one at a time.
 */
const asyncQueue = [];
export function itAsync(name, fn) {
  asyncQueue.push({ suite, name, fn });
}

export function eq(actual, expected, msg = '') {
  const a = JSON.stringify(actual), b = JSON.stringify(expected);
  if (a !== b) throw new Error(`${msg}\n    expected: ${b}\n    actual:   ${a}`);
}

export function ok(cond, msg = 'expected truthy') {
  if (!cond) throw new Error(msg);
}

export function close(actual, expected, tol = 1e-9, msg = '') {
  if (!(Math.abs(actual - expected) <= tol)) {
    throw new Error(`${msg}\n    expected ~${expected} (±${tol})\n    actual   ${actual}`);
  }
}

export function throws(fn, match, msg = 'expected a throw') {
  try { fn(); } catch (e) {
    if (match && !String(e.message).includes(match)) {
      throw new Error(`${msg}: wrong message\n    expected to contain: ${match}\n    actual: ${e.message}`);
    }
    return;
  }
  throw new Error(msg);
}

export async function report() {
  for (const t of asyncQueue) {
    try { await t.fn(); passed++; process.stdout.write('.'); }
    catch (e) {
      failed++; process.stdout.write('F');
      failures.push({ suite: t.suite, name: t.name, error: e });
    }
  }
  console.log(`\n\n${passed} passed, ${failed} failed`);
  for (const f of failures) {
    console.log(`\n✗ ${f.suite} > ${f.name}\n  ${f.error.message}`);
  }
  if (failed) process.exitCode = 1;
}
