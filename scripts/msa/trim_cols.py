#!/usr/bin/env python3
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
import sys

if len(sys.argv) != 4:
    print("Usage: trim_columns.py <input.fasta> <residues.txt> <output.fasta>")
    sys.exit(1)

msa_file, residue_file, out_file = sys.argv[1:4]

# Read target columns (1-based)
with open(residue_file) as f:
    cols = [int(x.strip()) for x in f if x.strip()]

alignment = AlignIO.read(msa_file, "fasta")
trimmed_records = []
for rec in alignment:
    seq = "".join(rec.seq[i-1] for i in cols)
    rec.seq = seq
    trimmed_records.append(rec)

AlignIO.write(MultipleSeqAlignment(trimmed_records), out_file, "fasta")
print(f"Wrote {len(trimmed_records)} sequences × {len(cols)} columns to {out_file}")
