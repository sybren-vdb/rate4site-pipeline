#!/usr/bin/env python3
"""
Map PDB/FASTA residue numbering → Rate4Site sequence indices
------------------------------------------------------------
Usage:
  python map_pdb_to_r4s_flex.py --a3m pair.a3m --pdb 7JV0_A.fasta --chain A
  python map_pdb_to_r4s_flex.py --a3m pair.a3m --pdb 7JV0.pdb --chain A
"""

import re
import argparse
from Bio import pairwise2
from Bio.PDB import PDBParser

parser = argparse.ArgumentParser(description="Map PDB or FASTA sequence to reference A3M sequence.")
parser.add_argument("--a3m", required=True, help="A3M alignment (reference = first seq)")
parser.add_argument("--pdb", required=True, help="PDB or FASTA file (chain-specific)")
parser.add_argument("--chain", required=True, help="Chain ID (used only if PDB)")
args = parser.parse_args()

# --- Step 1: read reference sequence from A3M ---
def read_first_seq_from_a3m(path):
    with open(path) as f:
        lines = f.read().splitlines()
    seq_lines = []
    reading = False
    for line in lines:
        if line.startswith(">"):
            if reading:
                break
            reading = True
            continue
        if reading:
            seq_lines.append(line.strip())
    seq = "".join(seq_lines)
    seq = re.sub(r"[a-z]", "", seq)  # remove lowercase insertions
    return seq.upper()

ref_seq = read_first_seq_from_a3m(args.a3m)
print(f"[INFO] Reference sequence length (ungapped): {len(ref_seq)}")

# --- Step 2: detect file type ---
def is_fasta(path):
    with open(path) as f:
        first = f.readline().strip()
        return first.startswith(">")

pdb_seq = ""
pdb_numbers = []

if is_fasta(args.pdb):
    # --- FASTA mode ---
    print("[INFO] Detected FASTA file.")
    with open(args.pdb) as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith(">")]
    pdb_seq = "".join(lines).upper()
    pdb_numbers = list(range(1, len(pdb_seq) + 1))
    print(f"[INFO] FASTA sequence length: {len(pdb_seq)}")

else:
    # --- PDB mode ---
    print("[INFO] Detected PDB file.")
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("pdb", args.pdb)
    chain = structure[0][args.chain]
    aa_map = {
        'ALA':'A','CYS':'C','ASP':'D','GLU':'E','PHE':'F','GLY':'G','HIS':'H',
        'ILE':'I','LYS':'K','LEU':'L','MET':'M','ASN':'N','PRO':'P','GLN':'Q',
        'ARG':'R','SER':'S','THR':'T','VAL':'V','TRP':'W','TYR':'Y'
    }
    for res in chain:
        if res.id[0] != " ":  # skip hetero/water
            continue
        if res.resname in aa_map:
            pdb_seq += aa_map[res.resname]
            pdb_numbers.append(res.id[1])
    print(f"[INFO] PDB chain {args.chain} length: {len(pdb_seq)} residues")

# --- Step 3: align sequences ---
alignment = pairwise2.align.globalxx(pdb_seq, ref_seq, one_alignment_only=True)[0]
pdb_aln, ref_aln = alignment.seqA, alignment.seqB
print(f"[INFO] Alignment score: {alignment.score}")

# --- Step 4: build mapping ---
mapping = []
pdb_i = ref_i = 0
for pa, ra in zip(pdb_aln, ref_aln):
    pdb_num = None
    if pa != "-":
        pdb_i += 1
        pdb_num = pdb_numbers[pdb_i - 1]
    if ra != "-":
        ref_i += 1
    if pa != "-" and ra != "-":
        mapping.append((pdb_num, pa, ref_i, ra))

# --- Step 5: write outputs ---
with open("mapping_table.tsv", "w") as out:
    out.write("pdb_resnum\tpdb_aa\tref_index\tref_aa\n")
    for pdb_num, pa, ref_i, ra in mapping:
        out.write(f"{pdb_num}\t{pa}\t{ref_i}\t{ra}\n")

print("[DONE] mapping_table.tsv written.")
with open("mapping_table.tsv") as f:
    for _ in range(5):
        print(f.readline().strip())
