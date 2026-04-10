# PrimedRPA-2.0-Development
Development of PrimedRPA 2.0

## Setup

### Option 1: Conda (recommended)

```bash
conda env create -f environment.yml
conda activate primedrpa
```

### Build BLAST database files

Run this once initially, and again whenever your background FASTA files change:

```bash
./scripts/build_blast_db.sh -o background_db -t background_db \
  GCF_000742135.1_ASM74213v1_genomic.fna \
  GCF_031316975.1_ASM3131697v1_genomic.fna \
  Pseudomonas_genomic
```

This generates:

- `background_db.nhr`, `background_db.nin`, `background_db.nsq`, etc. (BLAST DB)
- `background_db.fna` (combined FASTA)
- `background_db.fna.fai` (samtools FASTA index)
