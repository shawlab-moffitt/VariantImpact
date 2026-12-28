/**
 * version.js — tell the reader when they are looking at a cached old page.
 *
 * GitHub Pages serves everything with max-age=600, so for ten minutes after
 * a deploy a returning visitor gets whatever their browser already had. The
 * benign case is simply seeing yesterday's page. The bad case is that the
 * files expire independently: a fresh main.js can call a cached rnafold.js,
 * and the result does not look like a caching problem, it looks like a bug.
 *
 * So the page states the build it is running, and checks that against the
 * build actually deployed. The deployed value is fetched with cache:
 * 'no-store' -- any cached read would defeat the whole check.
 *
 * This cannot fix the mismatch; only a reload does that. What it can do is
 * stop the reader attributing a stale page to the analysis.
 */

const META = 'build';

/** The build stamped into this page, or null when running from a checkout. */
export function pageBuild() {
  const m = document.querySelector(`meta[name="${META}"]`);
  const v = m && m.getAttribute('content');
  return v && !v.startsWith('__') ? v : null;
}

/** The build currently deployed, read past every cache. */
export async function deployedBuild({ url = 'version.json' } = {}) {
  try {
    const r = await fetch(url, { cache: 'no-store' });
    if (!r.ok) return null;
    const d = await r.json();
    return d && d.commit ? String(d.commit) : null;
  } catch { return null; }
}

/**
 * Show the build, and a reload prompt when the page is out of date.
 * Does nothing at all when there is no stamp (a local checkout) or no
 * version.json, rather than nagging about a situation it cannot verify.
 */
export async function reportBuild(container) {
  const mine = pageBuild();
  if (!container) return null;

  if (mine) {
    const line = document.createElement('p');
    line.className = 'buildline';
    line.textContent = `Build ${mine.slice(0, 7)}`;
    container.appendChild(line);
  }

  const live = await deployedBuild();
  if (!mine || !live || mine === live) return { mine, live, stale: false };

  const warn = document.createElement('p');
  warn.className = 'buildstale';
  warn.textContent =
    `This page is a cached copy of build ${mine.slice(0, 7)}; ${live.slice(0, 7)} is ` +
    `deployed. Reload to update \u2014 until you do, parts of the page may be ` +
    `from different versions.`;
  const btn = document.createElement('button');
  btn.type = 'button';
  btn.textContent = 'Reload';
  btn.addEventListener('click', () => location.reload());
  warn.appendChild(document.createTextNode(' '));
  warn.appendChild(btn);
  container.prepend(warn);
  return { mine, live, stale: true };
}
