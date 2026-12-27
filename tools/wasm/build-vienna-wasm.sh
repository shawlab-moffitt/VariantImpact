#!/usr/bin/env bash
# Build ViennaRNA's RNAlib to WebAssembly.
#
# WHY A BUILD AND NOT A DOWNLOAD
# There is no official ViennaRNA WebAssembly distribution. The alternative was
# a hand-written folding model in JavaScript, and the usual outcome of that is
# visible in the wild: one project ships a Nussinov fallback whose "energy" is
# -1.5 x the pair count. In a report that is indistinguishable from a real free
# energy, and it is exactly what this codebase refuses to produce. Real engine
# or nothing.
#
# WHY IN CI
# emscripten is a large toolchain and the output is a binary. Building it on a
# runner means the .wasm the site serves is reproducible from source by anyone
# reading the workflow, not a blob somebody committed once.
#
# THE SOURCE URL IS DISCOVERED, NOT GUESSED
# The first attempt at this script constructed a download URL from the version
# string and failed in 35 seconds, before compiling anything -- and neither the
# project homepage nor its docs publish a stable tarball path. So the release
# asset is looked up through the GitHub API, which a runner can always reach,
# and the script says what it found. Guessing a URL twice is not a strategy.
set -euo pipefail

VERSION="${VIENNA_VERSION:-2.6.4}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${OUT_DIR:-$(pwd)/public/wasm}"
WORK="${WORK_DIR:-$(pwd)/.wasm-build}"

step() { CURRENT_STEP="$*"; printf '\n=== %s ===\n' "$*"; }
CURRENT_STEP="start"
trap 'rc=$?; [ $rc -eq 0 ] || printf "\n*** FAILED during: %s (exit %d) ***\n" "$CURRENT_STEP" "$rc"' EXIT

step "toolchain"
if ! command -v emcc >/dev/null; then
  echo "emcc is not on PATH. emsdk did not activate." >&2
  echo "PATH=$PATH" >&2
  exit 1
fi
emcc --version | head -1
python3 --version
curl --version | head -1

mkdir -p "$WORK" "$OUT"
cd "$WORK"

step "locate ViennaRNA $VERSION source"
if [ ! -d "ViennaRNA-$VERSION" ]; then
  API="https://api.github.com/repos/ViennaRNA/ViennaRNA/releases/tags/v$VERSION"
  echo "asking $API"
  # Written without an array: "${AUTH[@]}" on an empty array trips `set -u`
  # on some bash versions, which would fail here for a reason that has
  # nothing to do with the request.
  if [ -n "${GITHUB_TOKEN:-}" ]; then
    REL="$(curl -sSL -w '\n%{http_code}' -H "Authorization: Bearer $GITHUB_TOKEN" \
             -H 'Accept: application/vnd.github+json' "$API")" || true
  else
    REL="$(curl -sSL -w '\n%{http_code}' -H 'Accept: application/vnd.github+json' "$API")" || true
  fi
  CODE="$(printf '%s' "$REL" | tail -1)"
  REL="$(printf '%s' "$REL" | sed '$d')"
  echo "release API returned HTTP $CODE"
  if [ "$CODE" != "200" ]; then
    echo "could not read release metadata for v$VERSION" >&2
    printf '%s\n' "$REL" | head -5 >&2
    exit 1
  fi

  URL="$(printf '%s' "$REL" | python3 -c '
import json,sys,re
rel=json.load(sys.stdin)
assets=rel.get("assets",[])
names=[a["name"] for a in assets]
hit=[a for a in assets if re.fullmatch(r"ViennaRNA-.*\.tar\.gz", a["name"])]
if not hit:
    sys.stderr.write("no ViennaRNA-*.tar.gz asset on this release.\nassets: %s\n" % names)
    sys.exit(1)
print(hit[0]["browser_download_url"])
')" || exit 1
  echo "downloading $URL"
  curl -fsSL -o "src.tar.gz" "$URL"
  tar xzf src.tar.gz
  [ -d "ViennaRNA-$VERSION" ] || { echo "tarball did not unpack to ViennaRNA-$VERSION:" >&2; ls -1 >&2; exit 1; }
fi
echo "source at $WORK/ViennaRNA-$VERSION"

step "configure and compile RNAlib"
cd "ViennaRNA-$VERSION"
if [ ! -f install-wasm/lib/libRNA.a ]; then
  # --host is the one that matters, and configure said so itself:
  #   "cannot run C compiled programs. If you meant to cross compile, use
  #   `--host'."
  # Autoconf compiles a test program and then tries to RUN it. emcc emits
  # WebAssembly, which the runner cannot execute, so configure decided the
  # compiler was broken. Naming a host target puts it in cross-compilation
  # mode, where it compiles the tests without running them.
  #
  # --disable-simd and --disable-lto are defensive rather than diagnosed.
  # ViennaRNA 2.5+ dispatches on SSE4.1/AVX512, which has no meaning for a
  # wasm target, and emscripten's LTO is a common source of link-time
  # surprises. Autoconf treats an unrecognised --disable-* as a warning, not
  # an error, so neither can break a build that did not need them.
  #
  # The rest follow EternaJS, which has compiled these engines for a
  # production browser application for years.
  # ac_cv_func_*_0_nonnull: the rpl_malloc trap. When AC_FUNC_MALLOC cannot
  # RUN its test -- which is always, when cross-compiling -- autoconf assumes
  # the platform's malloc is broken and does `#define malloc rpl_malloc`,
  # expecting the package to ship a replacement. ViennaRNA ships none, so the
  # link ends in `undefined symbol: rpl_malloc`. Pre-seeding the cache tells
  # configure what it could not find out for itself: emscripten's malloc is
  # fine.
  emconfigure ./configure \
    --host=wasm32-unknown-emscripten \
    ac_cv_func_malloc_0_nonnull=yes \
    ac_cv_func_realloc_0_nonnull=yes \
    --without-perl --without-python --without-forester \
    --without-kinfold --without-rnalocmin --without-gsl \
    --without-swig --without-doc \
    --disable-simd --disable-lto \
    --disable-openmp --disable-shared --enable-static \
    --prefix="$(pwd)/install-wasm" \
    || { echo "--- config.log tail ---" >&2; tail -40 config.log >&2; exit 1; }
  # Build the LIBRARY only, not src/ as a whole.
  #
  # The failing object was RNAeval_cmdl.o -- gengetopt scaffolding for the
  # RNAeval command-line program. We are building a browser module and have
  # no use for any of the executables; building them only adds argument
  # parsers, terminal handling and more chances to fail at link time for
  # code that would be discarded. src/ViennaRNA is libRNA.a and its headers,
  # which is the whole of what the glue layer needs.
  if [ -d src/ViennaRNA ]; then
    emmake make -j"$(nproc 2>/dev/null || echo 2)" -C src/ViennaRNA
    emmake make -C src/ViennaRNA install
  else
    echo "src/ViennaRNA not present; falling back to all of src/" >&2
    emmake make -j"$(nproc 2>/dev/null || echo 2)" -C src
    emmake make -C src install
  fi
fi
ls -l install-wasm/lib/libRNA.a

step "check the glue against the installed headers"
echo "installed ViennaRNA headers (top level):"
# `|| true` on every diagnostic: the script runs under `set -euo pipefail`,
# where `ls missing | head` fails through the pipe and takes the build with
# it. A line that exists to explain a failure must not be able to cause one.
{ ls "ViennaRNA-$VERSION/install-wasm/include/ViennaRNA/" 2>/dev/null || true; } | head -30 || true
echo "layout header:"
ls "ViennaRNA-$VERSION/install-wasm/include/ViennaRNA/plotting/layouts.h" \
   "ViennaRNA-$VERSION/install-wasm/include/ViennaRNA/plot_layouts.h" 2>/dev/null \
   || echo "  none installed -- the glue declares naview_xy_coordinates itself"

# The declaration above is only safe if the symbol is really in the archive.
# Checking here turns a missing symbol into one clear line instead of a wall
# of wasm-ld output.
echo "coordinate functions the installed header declares:"
{ grep -nE '^[a-z_]*xy_coordinates|vrna_plot_coords' \
    "ViennaRNA-$VERSION/install-wasm/include/ViennaRNA/plotting/layouts.h" 2>/dev/null || true; } | head -10 || true
echo "layout symbol in libRNA.a:"
if command -v emnm >/dev/null; then NM=emnm; elif command -v llvm-nm >/dev/null; then NM=llvm-nm; else NM=""; fi
if [ -n "$NM" ]; then
  COUNT=$({ "$NM" "ViennaRNA-$VERSION/install-wasm/lib/libRNA.a" 2>/dev/null || true; } \
            | grep -c "simple_xy_coordinates" || true)
  echo "  simple_xy_coordinates occurrences: ${COUNT:-0}"
else
  echo "  (no nm available; the link will decide)"
fi
# The previous run failed here on an API that changed between versions.
# Printing the declarations the compiler will actually see makes the next
# mismatch obvious from the log instead of costing another round trip.
grep -n -A3 -E '^[a-z].*vrna_(pf_)?fold *\(' \
  "ViennaRNA-$VERSION/install-wasm/include/ViennaRNA/fold.h" \
  "ViennaRNA-$VERSION/install-wasm/include/ViennaRNA/part_func.h" 2>/dev/null \
  | head -40 || echo "(headers not where expected)"

step "link the browser module"
cd "$WORK"
emcc "$SCRIPT_DIR/vienna_glue.c" \
  -DVI_BUILD_VERSION="\"$VERSION\"" \
  -I"ViennaRNA-$VERSION/install-wasm/include" \
  "ViennaRNA-$VERSION/install-wasm/lib/libRNA.a" \
  -O3 \
  -s MODULARIZE=1 \
  -s EXPORT_ES6=1 \
  -s ENVIRONMENT=web,worker,node \
  -s ALLOW_MEMORY_GROWTH=1 \
  -s EXPORTED_RUNTIME_METHODS='["ccall","cwrap","UTF8ToString","stringToUTF8","lengthBytesUTF8"]' \
  -s EXPORTED_FUNCTIONS='["_vi_fold","_vi_pf_fold","_vi_version","_vi_params_id","_vi_layout_coords","_malloc","_free"]' \
  -o "$OUT/vienna.mjs"

step "done"
ls -lh "$OUT"
echo "ViennaRNA $VERSION -> $OUT/vienna.mjs"
