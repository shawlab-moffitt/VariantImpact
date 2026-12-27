/**
 * http.test.mjs — retry and timeout behaviour, with a stubbed fetch.
 *
 * Written after live testing showed Ensembl cold gene lookups taking
 * 10-21 s and returning 503 under load, against a client that had a 20 s
 * timeout and no retry at all.
 */
import { describe, it, itAsync, eq, ok } from './harness.mjs';

// The module reads globalThis.fetch and indexedDB at call time, so both can
// be stubbed here. Without indexedDB the cache layer no-ops, which is what
// we want for these tests.
const realFetch = globalThis.fetch;
const { getURL, FetchError, DEFAULT_TIMEOUT_MS, DEFAULT_RETRIES } =
  await import('../src/data/http.js');

function stubFetch(responses) {
  const calls = [];
  globalThis.fetch = async (url, opts) => {
    calls.push({ url, signal: opts?.signal });
    const next = responses.shift();
    if (!next) throw new Error('stub exhausted');
    if (next.throw) { const e = new Error(next.throw); e.name = next.name || 'TypeError'; throw e; }
    return {
      ok: next.status >= 200 && next.status < 300,
      status: next.status,
      statusText: next.statusText || '',
      headers: { get: (h) => (next.headers || {})[h.toLowerCase()] ?? null },
      text: async () => next.body ?? '{}',
    };
  };
  return calls;
}
const restore = () => { globalThis.fetch = realFetch; };

describe('HTTP defaults', () => {
  it('allows enough time for a cold Ensembl gene lookup', () => {
    // Measured: BRAF 17.9 s, TP53 21.3 s. A 20 s budget fails intermittently.
    ok(DEFAULT_TIMEOUT_MS >= 30000, `timeout is ${DEFAULT_TIMEOUT_MS} ms`);
  });
  it('retries by default', () => ok(DEFAULT_RETRIES >= 1));
});

describe('Retry on transient failures', () => {
  itAsync('retries a 503 and succeeds on a later attempt', async () => {
    const calls = stubFetch([
      { status: 503, statusText: 'Service Unavailable' },
      { status: 200, body: '{"ok":true}' },
    ]);
    const r = await getURL('https://example.org/a', { maxAgeMs: 0, retries: 2 });
    eq(r.data.ok, true);
    eq(calls.length, 2);
    restore();
  });

  itAsync('retries a 429', async () => {
    stubFetch([{ status: 429 }, { status: 200, body: '{"n":1}' }]);
    const r = await getURL('https://example.org/b', { maxAgeMs: 0, retries: 2 });
    eq(r.data.n, 1);
    restore();
  });

  itAsync('honours Retry-After when the service sends it', async () => {
    stubFetch([
      { status: 503, headers: { 'retry-after': '1' } },
      { status: 200, body: '{}' },
    ]);
    const waits = [];
    const t0 = Date.now();
    await getURL('https://example.org/c', {
      maxAgeMs: 0, retries: 1, onRetry: (i) => waits.push(i.waitMs),
    });
    eq(waits, [1000]);
    ok(Date.now() - t0 >= 900, 'should actually have waited');
    restore();
  });

  itAsync('does NOT retry a 404, which will never succeed', async () => {
    const calls = stubFetch([{ status: 404, statusText: 'Not Found' }]);
    let msg = '';
    try { await getURL('https://example.org/d', { maxAgeMs: 0, retries: 3 }); }
    catch (e) { msg = e.message; }
    eq(calls.length, 1, 'a 404 must not be retried');
    ok(msg.includes('does not exist'), msg);
    restore();
  });

  itAsync('gives up after the retry budget and says how many attempts were made', async () => {
    const calls = stubFetch([{ status: 503 }, { status: 503 }, { status: 503 }]);
    let msg = '';
    try { await getURL('https://example.org/e', { maxAgeMs: 0, retries: 2 }); }
    catch (e) { msg = e.message; }
    eq(calls.length, 3);
    ok(msg.includes('3 attempts'), msg);
    restore();
  });

  itAsync('retries a network error, then rethrows it with a readable message', async () => {
    const calls = stubFetch([{ throw: 'boom' }, { throw: 'boom' }]);
    let err = null;
    try { await getURL('https://example.org/f', { maxAgeMs: 0, retries: 1 }); }
    catch (e) { err = e; }
    eq(calls.length, 2);
    ok(err instanceof FetchError);
    ok(err.message.includes('network request failed'), err.message);
    restore();
  });

  itAsync('reports a timeout distinctly from a refusal', async () => {
    const calls = stubFetch([{ throw: 'aborted', name: 'AbortError' }]);
    let msg = '';
    try { await getURL('https://example.org/g', { maxAgeMs: 0, retries: 0, timeoutMs: 50 }); }
    catch (e) { msg = e.message; }
    eq(calls.length, 1);
    ok(msg.includes('timed out after 50 ms'), msg);
    restore();
  });

  itAsync('surfaces malformed JSON rather than returning a half-parsed object', async () => {
    stubFetch([{ status: 200, body: 'not json' }]);
    let msg = '';
    try { await getURL('https://example.org/h', { maxAgeMs: 0, retries: 0 }); }
    catch (e) { msg = e.message; }
    ok(msg.includes('not valid JSON'), msg);
    restore();
  });

  itAsync('returns text unparsed when asked for text', async () => {
    stubFetch([{ status: 200, body: 'ATOM  1 CA' }]);
    const r = await getURL('https://example.org/i', { maxAgeMs: 0, as: 'text', retries: 0 });
    eq(r.data, 'ATOM  1 CA');
    restore();
  });
});
