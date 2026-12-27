#!/usr/bin/env bash
# Build ViennaRNA's RNAlib to WebAssembly.
#
# WHY A BUILD AND NOT A DOWNLOAD
# There is no official ViennaRNA WebAssembly distribution. The alternative
# was a hand-written folding model in JavaScript, and the usual outcome of
# that is visible in the wild: one project ships a Nussinov fallback whose
# "energy" is -1.5 x the pair count. A number of that kind is indistinguishable
# from a real free energy in a report and is exactly what this codebase
# refuses to produce. So: the real engine, compiled, or nothing.
#
# WHY IN CI
# emscripten is a large toolchain and the result is a binary artifact. Building
# it in CI means the .wasm shipped to the site is reproducible from source by
# anyone reading the workflow, rather than a blob someone committed once.
#
# Configure flags follow EternaJS, which has compiled these engines for a
# production browser application for years.
set -euo pipefail

VERSION="${VIENNA_VERSION:-2.6.4}"
OUT="${OUT_DIR:-$(pwd)/public/wasm}"
WORK="${WORK_DIR:-$(pwd)/.wasm-build}"

command -v emcc >/dev/null || { echo "emcc not found: activate emsdk first" >&2; exit 1; }

mkdir -p "$WORK" "$OUT"
cd "$WORK"

if [ ! -d "ViennaRNA-$VERSION" ]; then
  curl -fsSLO "https://www.tbi.univie.ac.at/RNA/download/sourcecode/${VERSION%%.*}_${VERSION#*.}/ViennaRNA-$VERSION.tar.gz" \
    || curl -fsSLO "https://www.tbi.univie.ac.at/RNA/packages/source/ViennaRNA-$VERSION.tar.gz"
  tar xzf "ViennaRNA-$VERSION.tar.gz"
fi

cd "ViennaRNA-$VERSION"
if [ ! -f install-wasm/lib/libRNA.a ]; then
  emconfigure ./configure \
    --without-perl --without-python --without-python3 --without-forester \
    --without-kinfold --without-rnalocmin --without-gsl --without-svm \
    --without-doc --disable-openmp --disable-shared --enable-static \
    --prefix="$(pwd)/install-wasm"
  emmake make -j"$(nproc 2>/dev/null || echo 2)" -C src
  emmake make -C src install
fi

cd "$WORK"
cp "$(dirname "$0")/vienna_glue.c" . 2>/dev/null || cp "${GLUE:-/dev/null}" . 2>/dev/null || true

# Link RNAlib plus a tiny C surface into one ES module.
emcc vienna_glue.c \
  -I"ViennaRNA-$VERSION/install-wasm/include" \
  "ViennaRNA-$VERSION/install-wasm/lib/libRNA.a" \
  -O3 \
  -s MODULARIZE=1 \
  -s EXPORT_ES6=1 \
  -s ENVIRONMENT=web,worker \
  -s ALLOW_MEMORY_GROWTH=1 \
  -s EXPORTED_RUNTIME_METHODS='["ccall","cwrap","UTF8ToString","stringToUTF8","lengthBytesUTF8"]' \
  -s EXPORTED_FUNCTIONS='["_vi_fold","_vi_pf_fold","_vi_version","_vi_params_id","_malloc","_free"]' \
  -o "$OUT/vienna.mjs"

echo "built: $OUT/vienna.mjs + vienna.wasm (ViennaRNA $VERSION)"
