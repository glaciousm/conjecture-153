#!/usr/bin/env bash
# Downloads the five public assemblies from NCBI into data/ (about 95 MB of zips).
set -euo pipefail
mkdir -p data
for a in GCA_008632985.1 GCA_977969985.1 GCA_014885115.2 GCF_000150955.2 GCF_000149405.2; do
  curl -sS -L -o "data/$a.zip" "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$a/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF"
done
