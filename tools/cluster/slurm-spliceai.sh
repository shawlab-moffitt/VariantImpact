#!/bin/bash
#SBATCH --job-name=variantimpact-spliceai
#SBATCH --array=1-25        # must match the gene count; see check-genes below
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --time=08:00:00
#SBATCH --output=logs/spliceai_%A_%a.out
set -euo pipefail

# Precompute splice delta scores for the genes this repository caches.
# One array task per gene, so a failure costs one gene rather than the run.
#
#   sbatch tools/cluster/slurm-spliceai.sh
#
# Expects, in the environment or edited below:
#   REPO    checkout of VariantImpact (so data/genes/*.json is readable)
#   REF     GRCh38 reference FASTA, indexed (.fai alongside)
#   ANNO    annotation the model expects (GENCODE/MANE), or 'grch38'
#   MODELS  directory of OpenSpliceAI .pth weights for the 10000 nt context
#
# The locus sequence in the gene cache carries only 300 nt of flank, while the
# model needs 5,000 either side, so scoring reads from REF rather than from
# the cached sequence. The cache is used for the exon model and coordinates.

REPO="${REPO:-$PWD}"
ANNO="${ANNO:-grch38}"
SCOPE="${SCOPE:-locus}"           # locus | exons | junctions
THRESHOLD="${THRESHOLD:-0.01}"
WORK="${WORK:-$REPO/.spliceai-work}"

mkdir -p "$WORK" logs "$REPO/data/splice"
cd "$REPO"

mapfile -t GENES < <(python3 -c "
import json;print('\n'.join(sorted(json.load(open('data/genes/index.json'))['genes'])))
")
# Listing the cached genes only reads the repository, so it must work before
# REF and MODELS are set -- it is the first thing the README asks you to run.
if [ "${1:-}" = "check-genes" ]; then
  echo "${#GENES[@]} gene(s) cached; set --array=1-${#GENES[@]}"
  printf '%s\n' "${GENES[@]}"
  exit 0
fi

REF="${REF:?set REF to an indexed GRCh38 FASTA}"
MODELS="${MODELS:?set MODELS to the OpenSpliceAI weights directory}"

SYM="${GENES[$((SLURM_ARRAY_TASK_ID-1))]:-}"
if [ -z "$SYM" ]; then
  echo "no gene for task $SLURM_ARRAY_TASK_ID (array larger than the ${#GENES[@]} cached genes)"
  exit 0
fi
if [ ! -f "data/genes/$SYM.json" ]; then
  echo "FATAL: data/genes/$SYM.json is missing; refresh the reference cache first" >&2
  exit 1
fi
echo "=== $SYM (task $SLURM_ARRAY_TASK_ID of ${#GENES[@]}) ==="

python3 tools/cluster/make-splice-vcf.py "$SYM" --scope "$SCOPE" --out "$WORK/$SYM.vcf"

# Flags verified against openspliceai/openspliceai.py (variant subparser).
#   -f 10000      full-context model, the one comparable to published SpliceAI
#   -t pytorch    OpenSpliceAI's own weights; keras is for the original models
#   -b            batched inference. >1 is pytorch-only and is most of the
#                 reason a GPU helps here, since each task feeds it hundreds
#                 of thousands of windows
#   -M 0          keep all four raw scores instead of masking annotated gains
openspliceai variant \
  -R "$REF" -A "$ANNO" \
  -I "$WORK/$SYM.vcf" -O "$WORK/$SYM.scored.vcf" \
  -m "$MODELS" -f 10000 -t pytorch -D 50 -M 0 -p 2 -b "${BATCH:-32}"

python3 tools/cluster/vcf-to-splice-table.py \
  --vcf "$WORK/$SYM.scored.vcf" --meta "$WORK/$SYM.vcf.meta.json" \
  --model "OpenSpliceAI 10000nt $(basename "$MODELS")" \
  --computed-on "${CLUSTER_NAME:-$(hostname -s)}" \
  --threshold "$THRESHOLD" \
  --out "data/splice/$SYM.json"

echo "=== $SYM done ==="
