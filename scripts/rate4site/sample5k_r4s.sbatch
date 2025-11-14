#!/bin/bash
#SBATCH --job-name=sample5k-r4s
#SBATCH --partition=normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

# --------- user inputs (edit these two if needed) ----------
INPUT_FASTA="clustered_rep_seq.fasta"   # your cleaned+clustered FASTA
OUTDIR="run_5k_$(date +%Y%m%d_%H%M%S)" # new folder for outputs
N_SAMP=5000
SEED=42
MODEL="JTT"
# -----------------------------------------------------------

set -euxo pipefail

# Activate your tools
source ~/miniconda3/etc/profile.d/conda.sh
conda activate evoenv

# Create output folder structure
mkdir -p "${OUTDIR}"/{logs,tmp}

IQTREE=$(command -v iqtree3)

# Record environment for reproducibility
{
  echo "Started: $(date)"
  echo "Host: $(hostname)"
  echo "Cores: ${SLURM_CPUS_PER_TASK}"
  echo "Conda env: $(conda info --json | grep -E '"active_prefix"' || true)"
  which seqkit || true
  which seqtk  || true
  which iqtree3 || true
  which rate4site || true
} > "${OUTDIR}/run_meta.txt" 2>&1

# 1) Down-sample to N_SAMP (reproducible)
if [ ! -s "${INPUT_FASTA}" ]; then
  echo "ERROR: INPUT_FASTA '${INPUT_FASTA}' not found or empty"; exit 1
fi

TOTAL=$(grep -c "^>" "${INPUT_FASTA}")
TARGET=${N_SAMP}
if [ "${TOTAL}" -lt "${N_SAMP}" ]; then
  TARGET=${TOTAL}
fi

SAMP_FASTA="${OUTDIR}/reps_${TARGET}.fasta"
SAMP_IDS="${OUTDIR}/reps_${TARGET}.ids"

if command -v seqkit >/dev/null 2>&1; then
  # uniform sample without replacement
  seqkit sample -n "${TARGET}" -s "${SEED}" "${INPUT_FASTA}" > "${SAMP_FASTA}"
  # save chosen headers (IDs)
  seqkit fx2tab -n "${SAMP_FASTA}" | cut -f1 > "${SAMP_IDS}"
elif command -v seqtk >/dev/null 2>&1; then
  # seqtk samples with replacement by default; use awk reservoir if exact w/o replacement is critical
  seqtk sample -s"${SEED}" "${INPUT_FASTA}" "${TARGET}" > "${SAMP_FASTA}"
  grep "^>" "${SAMP_FASTA}" | sed 's/^>//' > "${SAMP_IDS}"
else
  # POSIX awk reservoir sampling fallback (no dependencies)
  awk -v m="${TARGET}" -v seed="${SEED}" '
    BEGIN{srand(seed)}
    /^>/ {hdr[++k]=$0; next}
    {seq[k]=seq[k] $0 "\n"}
    END{
      n=k; if(n<m) m=n
      for(i=1;i<=m;i++) idx[i]=i
      for(i=m+1;i<=n;i++){ j=int(rand()*i)+1; if(j<=m) idx[j]=i }
      for(i=1;i<=m;i++){ t=idx[i]; print hdr[t]; printf "%s", seq[t] }
    }' "${INPUT_FASTA}" > "${SAMP_FASTA}"
  grep "^>" "${SAMP_FASTA}" | sed 's/^>//' > "${SAMP_IDS}"
fi

# Quick sanity
grep -c "^>" "${SAMP_FASTA}" | tee -a "${OUTDIR}/run_meta.txt"
awk 'BEGIN{max=0} !/^>/{if(length($0)>max)max=length($0)} END{print "MaxLine:",max}' "${SAMP_FASTA}" >> "${OUTDIR}/run_meta.txt"

# 2) IQ-TREE on the subset
PREFIX="${OUTDIR}/iqtree_5k"
"${IQTREE}" \
  -s "${SAMP_FASTA}" \
  -m "${MODEL}" \
  -nt "${SLURM_CPUS_PER_TASK}" \
  -pre "${PREFIX}" \
  -redo \
  --safe

# 3) Rate4Site using the IQ-TREE tree
apptainer exec rate4site_r4s.sif rate4site \
  -s "${SAMP_FASTA}" \
  -t "${PREFIX}.treefile" \
  -o "${OUTDIR}/reps_${TARGET}.r4s"

echo "Finished: $(date)" >> "${OUTDIR}/run_meta.txt"
echo "All outputs in: ${OUTDIR}"
