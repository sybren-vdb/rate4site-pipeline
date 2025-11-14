#!/usr/bin/env python3
import argparse, sys
from Bio import AlignIO

def load_indices(path):
    wanted = []
    with open(path) as f:
        for line in f:
            line=line.strip()
            if not line or line.startswith("#"): continue
            try:
                wanted.append(int(line))
            except ValueError:
                sys.exit(f"Non-integer index in {path}: {line}")
    if not wanted:
        sys.exit("No indices found.")
    return wanted

def find_record(aln, query):
    # match by exact ID first, then substring in id/description
    for rec in aln:
        if rec.id == query:
            return rec
    for rec in aln:
        if (query in rec.id) or (query in rec.description):
            return rec
    sys.exit(f"Sequence '{query}' not found in alignment.")

def main():
    p = argparse.ArgumentParser(description="Map sequence residue indices -> MSA column numbers (1-based).")
    p.add_argument("-m","--msa", required=True, help="MSA file (FASTA/A3M)")
    p.add_argument("-q","--query", required=True, help="Query sequence ID or substring")
    p.add_argument("-i","--indices", required=True, help="Text file of residue indices (1-based, one per line)")
    p.add_argument("--a3m", action="store_true", help="Treat lowercase letters as insertions (ignore in counting)")
    args = p.parse_args()

    # Biopython treats A3M as FASTA; we handle lowercase via --a3m
    aln = AlignIO.read(args.msa, "fasta")
    rec = find_record(aln, args.query)
    seq = str(rec.seq)

    targets = load_indices(args.indices)
    target_set = set(targets)
    mapping = {}  # seq_index -> msa_column

    res_idx = 0
    for col, aa in enumerate(seq, start=1):  # col = MSA column (1-based)
        if aa in "-.":        # alignment gap in query
            continue
        if args.a3m and aa.islower():  # insertion in A3M (relative to master)
            continue
        res_idx += 1  # this is the next ungapped residue index in the query
        if res_idx in target_set:
            mapping[res_idx] = col
            if len(mapping) == len(targets):
                break

    # Report in the same order as input
    print("#seq_index\tmsa_column")
    for k in targets:
        if k in mapping:
            print(f"{k}\t{mapping[k]}")
        else:
            print(f"{k}\tNA", file=sys.stderr)

if __name__ == "__main__":
    main()
