/**
 * http.js — fetch with explicit failure reporting and an IndexedDB cache.
 *
 * Reference data is fetched in the browser from public APIs. There is no
 * application server. When a fetch fails the error is surfaced; no module in
 * this application is permitted to continue with substituted data.
 */

const DB_NAME = 'variantimpact-cache';
const STORE = 'responses';
const DB_VERSION = 1;

let dbPromise = null;

function openDB() {
  if (typeof indexedDB === 'undefined') return Promise.resolve(null);
  if (dbPromise) return dbPromise;
  dbPromise = new Promise((resolve) => {
    const req = indexedDB.open(DB_NAME, DB_VERSION);
    req.onupgradeneeded = () => {
      const db = req.result;
      if (!db.objectStoreNames.contains(STORE)) {
        db.createObjectStore(STORE, { keyPath: 'url' });
      }
    };
    req.onsuccess = () => resolve(req.result);
    req.onerror = () => resolve(null);
  });
  return dbPromise;
}

async function cacheGet(url, maxAgeMs) {
  const db = await openDB();
  if (!db) return null;
  return new Promise((resolve) => {
    const tx = db.transaction(STORE, 'readonly');
    const req = tx.objectStore(STORE).get(url);
    req.onsuccess = () => {
      const rec = req.result;
      if (!rec) return resolve(null);
      if (maxAgeMs && Date.now() - rec.fetchedAt > maxAgeMs) return resolve(null);
      resolve(rec);
    };
    req.onerror = () => resolve(null);
  });
}

async function cachePut(url, body, contentType) {
  const db = await openDB();
  if (!db) return;
  try {
    const tx = db.transaction(STORE, 'readwrite');
    tx.objectStore(STORE).put({ url, body, contentType, fetchedAt: Date.now() });
  } catch { /* cache is an optimisation; never fatal */ }
}

export async function clearCache() {
  const db = await openDB();
  if (!db) return;
  const tx = db.transaction(STORE, 'readwrite');
  tx.objectStore(STORE).clear();
}

export class FetchError extends Error {
  constructor(message, { url, status, cause } = {}) {
    super(message);
    this.name = 'FetchError';
    this.url = url; this.status = status; this.cause = cause;
  }
}

/**
 * @param {string} url
 * @param {Object} opts
 * @param {'json'|'text'} [opts.as='json']
 * @param {number} [opts.maxAgeMs] cache lifetime; 0/undefined disables reuse
 * @param {number} [opts.timeoutMs=20000]
 * @param {Object} [opts.headers]
 */
/**
 * Status codes worth retrying. Ensembl in particular returns 503 under load
 * and 429 when rate-limited; both clear on their own within seconds.
 */
const RETRYABLE = new Set([429, 500, 502, 503, 504]);

/** Default timeout. Measured cold gene lookups against Ensembl's
 *  lookup/symbol with expand=1 take 10-21 s, so a 20 s budget fails
 *  intermittently on exactly the first request a user makes. */
export const DEFAULT_TIMEOUT_MS = 45000;
export const DEFAULT_RETRIES = 2;

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

export async function getURL(url, opts = {}) {
  const {
    as = 'json', maxAgeMs = 7 * 24 * 3600 * 1000,
    timeoutMs = DEFAULT_TIMEOUT_MS, headers = {},
    retries = DEFAULT_RETRIES, onRetry = null,
  } = opts;

  const cached = await cacheGet(url, maxAgeMs);
  if (cached) {
    return { data: as === 'json' ? JSON.parse(cached.body) : cached.body, fromCache: true, url };
  }

  let res, lastErr;
  for (let attempt = 0; attempt <= retries; attempt++) {
    if (attempt > 0) {
      // Exponential backoff, honouring Retry-After when the service sends it.
      const wait = lastErr?.retryAfterMs ?? Math.min(1000 * 2 ** (attempt - 1), 8000);
      if (onRetry) onRetry({ url, attempt, waitMs: wait, reason: lastErr?.message });
      await sleep(wait);
    }
    const ctrl = new AbortController();
    const timer = setTimeout(() => ctrl.abort(), timeoutMs);
    try {
      res = await fetch(url, {
        signal: ctrl.signal,
        headers: { Accept: as === 'json' ? 'application/json' : 'text/plain', ...headers },
      });
      clearTimeout(timer);
    } catch (e) {
      clearTimeout(timer);
      lastErr = new FetchError(
        e.name === 'AbortError'
          ? `request timed out after ${timeoutMs} ms: ${url}`
          : `network request failed (the page may be offline, or the service may ` +
            `be blocking cross-origin requests): ${url}`,
        { url, cause: e }
      );
      res = null;
      if (attempt === retries) throw lastErr;
      continue;
    }

    if (res.ok) break;

    if (RETRYABLE.has(res.status) && attempt < retries) {
      const ra = Number(res.headers.get('retry-after'));
      lastErr = new FetchError(`${res.status} ${res.statusText} from ${url}`, { url, status: res.status });
      lastErr.retryAfterMs = Number.isFinite(ra) && ra > 0 ? Math.min(ra * 1000, 15000) : null;
      res = null;
      continue;
    }

    throw new FetchError(
      `${res.status} ${res.statusText} from ${url}` +
      (res.status === 404 ? ' — the requested record does not exist'
        : RETRYABLE.has(res.status)
          ? ` — the service is busy; ${retries + 1} attempts were made`
          : ''),
      { url, status: res.status }
    );
  }
  if (!res) throw lastErr || new FetchError(`request failed: ${url}`, { url });

  const text = await res.text();
  await cachePut(url, text, res.headers.get('content-type') || '');
  let data;
  if (as === 'json') {
    try { data = JSON.parse(text); }
    catch (e) { throw new FetchError(`response was not valid JSON: ${url}`, { url, cause: e }); }
  } else { data = text; }
  return { data, fromCache: false, url };
}
