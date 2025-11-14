#!/usr/bin/env bash
# Prepare an A3M for Rate4Site / query-indexed conservation:
# - Re-root to put the desired master/query first
# - Ungap the master (define columns)
# - Explicitly project all sequences onto the master (drop lowercase inserts)
# - Normalize wrapping with reformat.pl
# - Run hhfilter with -id / -cov (no -M needed)
#
# Usage:
#   ./prep_for_rate4site.sh -i pair.match.a3m -o pair.match.filt.a3m -m ">101" -id 80 -cov 75
#
# Notes:
# - The -m value must match the start of the master header line (e.g., ">101").
# - Requires HHsuite tools in PATH: reformat.pl, hhfilter

set -euo pipefail

# ---- defaults ----
ID=80
COV=75
IN=""
OUT=""
MASTER_HEADER=""

# ---- parse args ----
while [[ $# -gt 0 ]]; do
  case "$1" in
    -i|--in) IN="$2"; shift 2;;
    -o|--out) OUT="$2"; shift 2;;
    -m|--master) MASTER_HEADER="$2"; shift 2;;
    -id) ID="$2"; shift 2;;
    -cov) COV="$2"; shift 2;;
    -h|--help)
      sed -n '1,120p' "$0"; exit 0;;
    *) echo "Unknown arg: $1" >&2; exit 2;;
  esac
done

if [[ -z "${IN}" || -z "${OUT}" || -z "${MASTER_HEADER}" ]]; then
  echo "Usage: $0 -i <in.a3m> -o <out.a3m> -m \">MASTER_HEADER\" [-id N] [-cov N]" >&2
  exit 2
fi

# ---- prereq checks ----
command -v reformat.pl >/dev/null 2>&1 || { echo "reformat.pl not found in PATH" >&2; exit 1; }
command -v hhfilter >/dev/null 2>&1 || { echo "hhfilter not found in PATH" >&2; exit 1; }

# ---- temp files ----
TMPDIR="$(mktemp -d -t a3mfix.XXXXXXXX)"
trap '[[ -n "${KEEP_TMP:-}" ]] || rm -rf "$TMPDIR"' EXIT

STEP1="$TMPDIR/step1.master_first.a3m"
STEP2="$TMPDIR/step2.master_ungapped.a3m"
STEP3="$TMPDIR/step3.projected.a3m"
STEP4="$TMPDIR/step4.projected.clean.a3m"

# ---- 1) Re-root: put the master first ----
# We match the header beginning right after '>' against MASTER_HEADER without its leading '>'
MASTER_TOKEN="${MASTER_HEADER#>}"

awk -v tok="$MASTER_TOKEN" '
  BEGIN{RS=">"; ORS=""}
  NR==1 { next }  # skip possible preface before first ">"
  {
    split($0, lines, "\n");
    hdr = lines[1];
    rec = ">"$0;
    if (index(hdr, tok) == 1) { master = rec; next; }
    other[++n] = rec;
  }
  END{
    if (!length(master)) { print "ERROR: master header starting with >" tok " not found\n" > "/dev/stderr"; exit 1 }
    print master;
    for (i=1; i<=n; i++) print other[i];
  }
' "$IN" > "$STEP1"

# ---- 2) Ungap the master sequence ONLY ----
awk '
  /^>/ {hdr++; print; next}
  hdr==1 { gsub("-", ""); gsub(/[ \t\r]/,""); print; next }
  { gsub(/[ \t\r]/,""); print }
' "$STEP1" > "$STEP2"

# ---- 3) Explicitly project onto the master: drop lowercase inserts in ALL rows ----
awk '
  /^>/ {print; next}
  { gsub(/[a-z]/, ""); print }
' "$STEP2" > "$STEP3"

# ---- 4) Normalize wrapping/formatting ----
reformat.pl a3m a3m "$STEP3" "$STEP4" >/dev/null

# ---- 5) Filter by identity/coverage (no -M needed; already projected) ----
hhfilter -i "$STEP4" -o "$OUT" -id "$ID" -cov "$COV" >/dev/null

# ---- Sanity checks ----
LENSET=$(awk '/^>/{if(n)print len; len=0; n=1; next} {gsub(/[ \t\r\n]/,""); len+=length} END{print len}' "$OUT" | sort -u | xargs)
NSEQ=$(grep -c '^>' "$OUT" || true)

echo "OK: wrote $OUT"
echo "  sequences retained: $NSEQ"
echo "  unique printed lengths (should be one number): $LENSET"
