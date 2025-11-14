#!/usr/bin/env bash
set -euo pipefail

# === user inputs ===
A3M_IN="${1:-pair.a3m}"              # a3m from Boltz/ColabFold
RES_LIST="${2:-residues.txt}"        # one integer per line, ref-seq residue numbers
REF_ID="${3:-}"                      # optional: explicit reference sequence ID (exact a3m header w/o description)
                                     # if blank, we'll use the FIRST sequence in the alignment as reference

# === tool detection ===
IQTREE_BIN=""
if command -v iqtree3 >/dev/null 2>&1; then IQTREE_BIN="iqtree3";
elif command -v iqtree2 >/devnull 2>&1; then IQTREE_BIN="iqtree2";
elif command -v iqtree >/dev/null 2>&1; then IQTREE_BIN="iqtree";
else echo "ERROR: IQ-TREE not found (iqtree3/2). Load a module or add to PATH."; exit 1; fi
if [ -f ~/rate4site_3.0.0.sif ]; then
    RATE4SITE="apptainer exec ~/rate4site_3.0.0.sif rate4site"
else
    command -v rate4site >/dev/null 2>&1 || {
        echo "ERROR: rate4site not found (and no .sif image detected)."
        exit 1
    }
    RATE4SITE="rate4site"
fi
command -v python3 >/dev/null 2>&1   || { echo "ERROR: python3 not found."; exit 1; }

# === sanity on inputs ===
[[ -s "$A3M_IN" ]] || { echo "ERROR: $A3M_IN not found or empty."; exit 1; }
[[ -s "$RES_LIST" ]] || { echo "ERROR: $RES_LIST not found or empty."; exit 1; }

# === step 1: convert & clean alignment ===
# - remove lowercase a3m insertions
# - strip gaps from start/end only where they are ALL-gap columns (rare; safety)
# - sanitize headers (no spaces; <=30 chars; unique suffixes)
# - drop sequences with >80% gaps or >10% invalid aa
# - dedup identical sequences
# - ensure all sequences same length

python3 - "$A3M_IN" "$REF_ID" << 'PY'
import sys, re, hashlib
from collections import defaultdict

a3m_in = sys.argv[1]
ref_id_cli = sys.argv[2] if sys.argv[2] else None

def read_a3m(path):
    seqs, ids = [], []
    with open(path) as f:
        h = None; s = []
        for line in f:
            line=line.rstrip("\n")
            if line.startswith(">"):
                if h is not None:
                    seqs.append("".join(s)); s=[]
                h=line[1:].split()[0]  # take first token as id
                ids.append(h)
            else:
                s.append(line)
        if ids and s: seqs.append("".join(s))
    if len(ids)!=len(seqs) or not ids:
        sys.exit("A3M parse error / no sequences.")
    return ids, seqs

ids, seqs = read_a3m(a3m_in)

# a3m: lowercase are insertions relative to query; drop them for ALL sequences
seqs = [re.sub(r"[a-z]", "", s) for s in seqs]

# choose reference: cli or first
ref_id = ref_id_cli or ids[0]
if ref_id not in ids:
    sys.exit(f"Reference ID '{ref_id}' not found in A3M headers. Present IDs (first 5): {ids[:5]}")

L = len(seqs[0])
if any(len(s)!=L for s in seqs):
    # will fix later after filtering; but report now
    pass

# sanitize headers (Rate4Site/PHYLIP-style safety)
def sanitize(h):
    h = re.sub(r"\s+", "_", h)
    h = re.sub(r"[^A-Za-z0-9_.-]", "_", h)
    return h[:30]  # keep short

orig2san = {}
seen = set()
for h in ids:
    base = sanitize(h)
    new = base
    i=1
    while new in seen:
        suffix = f"_{i}"
        new = (base[:(30-len(suffix))] + suffix)
        i+=1
    seen.add(new)
    orig2san[h]=new

# filter sequences with too many gaps/invalids
valid=set(list("ACDEFGHIKLMNPQRSTVWYXBZJUO-")) # allow uncommon; will count invalids separately
def qual(s):
    g = s.count("-")/len(s)
    inv = sum(1 for c in s if c.upper() not in valid)/len(s)
    return g, inv

ids2, seqs2 = [], []
for h,s in zip(ids, seqs):
    g,inv = qual(s)
    if g>0.80 or inv>0.10 or len(s)==0:
        continue
    ids2.append(h); seqs2.append(s.upper())

# make all equal length (rare A3M edge). We keep columns where at least one non-gap exists.
cols_to_keep=[]
for j in range(len(seqs2[0])):
    col=[s[j] for s in seqs2 if j < len(s)]
    if any(c!="-" for c in col):
        cols_to_keep.append(j)
def project(s):
    return "".join(s[j] for j in cols_to_keep)
seqs2=[project(s) for s in seqs2]
L = len(seqs2[0])
assert all(len(s)==L for s in seqs2), "Post-projection length mismatch."

# deduplicate identical sequences (keep first occurrence)
seen_md5=set()
ids3, seqs3 = [], []
for h,s in zip(ids2, seqs2):
    md5=hashlib.md5(s.encode()).hexdigest()
    if md5 in seen_md5: 
        continue
    seen_md5.add(md5)
    ids3.append(h); seqs3.append(s)

# ensure reference survives
if ref_id not in ids3:
    sys.exit("Reference sequence was filtered out; relax thresholds or check its gaps.")
ref_idx = ids3.index(ref_id)

# write clean FASTA with sanitized ids
with open("clean.fasta","w") as out:
    for h,s in zip(ids3, seqs3):
        out.write(f">{orig2san[h]}\n{s}\n")

# write mapping from sanitized id back to original
with open("id_map.tsv","w") as m:
    m.write("sanitized_id\toriginal_id\n")
    for h in ids3:
        m.write(f"{orig2san[h]}\t{h}\n")

# build reference index map (ungapped ref residue # -> alignment column #, both 1-based)
ref_san = orig2san[ref_id]
ref_seq = seqs3[ref_idx]
map_rows=[]
rnum=0
for j,c in enumerate(ref_seq, start=1):
    if c!="-":
        rnum+=1
        map_rows.append((rnum,j,c))
with open("ref_map.tsv","w") as f:
    f.write("ref_resnum\taln_col\tAA\n")
    for r in map_rows:
        f.write(f"{r[0]}\t{r[1]}\t{r[2]}\n")

# quick alignment integrity prints
print(f"[CLEAN] sequences kept: {len(ids3)}; length: {L}")
print(f"[CLEAN] reference id (sanitized): {ref_san}")
PY
