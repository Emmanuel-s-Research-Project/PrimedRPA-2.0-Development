# PrimedRPA-2.0-Development
Development of PrimedRPA 2.0

## Setup

### Option 1: Conda (recommended)

```bash
conda env create -f environment.yml
conda activate primedrpa
```

### Build BLAST database files

Run this once initially, and again whenever `LentivirusDB.txt` changes:

```bash
./scripts/build_blast_db.sh
```

This generates:

- `LentivirusDB.nhr`, `LentivirusDB.nin`, `LentivirusDB.nsq`, etc. (BLAST DB)
- `LentivirusDB.txt.fai` (samtools FASTA index)
