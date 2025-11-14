# Rate4Site + IQ-TREE Conservation Pipeline

This repository provides a lightweight, reproducible pipeline for generating
residue–level evolutionary conservation scores using **Rate4Site**, combined
with alignment cleaning, reference indexing, and optional phylogenetic
tree inference using **IQ-TREE**.

It is designed for protein structure and machine-learning workflows where
clean residue–to–alignment mappings and consistent MSAs are required.

---

## Features

### **MSA Processing**
- Clean, ungap, and project A3M files for Rate4Site
- Drop lowercase insertions and badly formatted sequences
- Filter sequences by identity and coverage (HH-suite)
- Trim, project, and map alignment columns

### **Phylogenetic Tree Inference**
- IQ-TREE SLURM batch script for fast model-based tree generation

### **Conservation Scoring**
- Automated Rate4Site job runner
- SLURM-ready `.sbatch` scripts for multi-job scaling
- Mapping between PDB residue numbering ↔ MSA columns

### **Utilities**
- Convert sequence positions to alignment columns
- Clean FASTA/A3M files
- Verify reference sequence indexing

---

## Repository Layout

\`\`\`
scripts/
  msa/
    prep_for_rate4site.sh        # Clean + project A3M files for R4S
    trim_cols.py                 # Trim alignment columns
    seq_idx_to_msa_cols.py       # Map sequence indices → MSA columns
    map_pdb_to_r4s.py            # PDB residue index → Rate4Site index mapper

  rate4site/
    run_r4s.sh                   # Wrapper for Rate4Site runs
    sample5k_r4s.sbatch          # SLURM batch script

  iqtree/
    iqtree_clean.sbatch          # SLURM script for IQ-TREE
\`\`\`

---

## Installation

You can create the environment using:

\`\`\`bash
conda env create -f environment.yml
conda activate r4s_env
\`\`\`

---

## Example Usage

### 1. Prepare MSA for Rate4Site

\`\`\`bash
bash scripts/msa/prep_for_rate4site.sh \
    -i pair.match.a3m \
    -o pair.cleaned.a3m \
    -m ">QUERYID"
\`\`\`

### 2. Build Tree with IQ-TREE

\`\`\`bash
sbatch scripts/iqtree/iqtree_clean.sbatch pair.cleaned.a3m
\`\`\`

### 3. Run Rate4Site

\`\`\`bash
bash scripts/rate4site/run_r4s.sh pair.cleaned.a3m
\`\`\`

### 4. Map PDB residues → MSA columns → Rate4Site indices

\`\`\`bash
python scripts/msa/map_pdb_to_r4s.py my.pdb ref_map.tsv
\`\`\`

---

## Requirements
- Python 3.10+
- HH-suite (reformat.pl, hhfilter)
- IQ-TREE 2 or 3
- Rate4Site (native binary or Apptainer image)
- Conda for environment management

See: \`environment.yml\`.

---

## License
MIT
