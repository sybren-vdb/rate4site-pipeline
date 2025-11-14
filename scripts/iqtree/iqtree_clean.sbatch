#!/bin/bash
#SBATCH --job-name=iqtree-clean
#SBATCH --partition=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate evoenv

# USAGE:
# sbatch iqtree_clean.sbatch clean_unique.fasta failed_compo.txt iqtree_clean
#
#   $1 = input fasta (unfiltered)
#   $2 = file with IDs that FAILED composition chi^2 (one seq name per line)
#   $3 = iqtree prefix

IN_FASTA="$1"
FAILED_LIST="$2"
PREFIX="$3"

# temp files
FILTER1="${PREFIX}_nofail.fasta"
FILTER2="${PREFIX}_nofail_nogap.fasta"

echo "[1/4] Filtering out sequences that failed composition chi^2 ..."
# Make a pattern file that awk can use fast
# We'll build an associative array of bad IDs and skip them
awk -v bad="$FAILED_LIST" '
    BEGIN{
        while ((getline line < bad) > 0) {
            gsub(/^[ \t]+|[ \t]+$/, "", line)
            if (line != "") badids[line]=1
        }
    }
    /^>/{
        # extract id up to first space
        hdr=$0
        sub(/^>/, "", hdr)
        split(hdr, parts, /[ \t]/)
        id=parts[1]
        keep = !(id in badids)
    }
    {
        if (keep) print $0
    }
' "$IN_FASTA" > "$FILTER1"

echo "[2/4] Removing sequences with >50% gaps ..."
# We assume protein MSA with -, ., ? as gaps; adjust if needed
awk -v maxgap=0.5 '
    /^>/{
        if (seqname != "") {
            # process previous
            len = length(seq)
            if (len > 0) {
                gsub(/[^-\.?]/, "", seq)      # count gaps
                gapcount = length(seq)
                gapfrac = gapcount / len
                if (gapfrac <= maxgap) {
                    print header
                    print seqfull
                }
            }
        }
        header = $0
        seq = ""
        seqfull = ""
        seqname = substr($0,2)
        next
    }
    {
        line=$0
        gsub(/[ \t\r]/, "", line)
        seq = seq line
        seqfull = seqfull $0
    }
    END{
        if (seqname != "") {
            len = length(seq)
            if (len > 0) {
                gsub(/[^-\.?]/, "", seq)
                gapcount = length(seq)
                gapfrac = (len>0)? gapcount/len : 1
                if (gapfrac <= maxgap) {
                    print header
                    print seqfull
                }
            }
        }
    }
' "$FILTER1" > "$FILTER2"

echo "[3/4] Running IQ-TREE on filtered alignment ..."
iqtree3 \
  -s "$FILTER2" \
  -m JTT \
  -nt $SLURM_CPUS_PER_TASK \
  -pre "$PREFIX" \
  -redo \
  --safe

echo "[4/4] Done. Filtered FASTA: $FILTER2 ; IQ-TREE prefix: $PREFIX"
