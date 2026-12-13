#!/usr/bin/env bash
# Project 4: AMR genome scan
# Downloads 4 bacterial reference genomes from NCBI and screens each one with AMRFinderPlus.
# Run in WSL Ubuntu from this folder:  conda activate amr  &&  bash run_amrfinder.sh
set -euo pipefail

# 1. Download the genomes from NCBI RefSeq
datasets download genome accession GCF_000072485.1 GCF_000006765.1 GCF_000240185.1 GCF_000005845.2 \
    --include genome --filename genomes.zip
unzip -o genomes.zip -d genomes_raw
mkdir -p genomes results

# 2. Copy each genome out with a readable name
cp genomes_raw/ncbi_dataset/data/GCF_000072485.1/*.fna genomes/S_maltophilia_K279a.fna
cp genomes_raw/ncbi_dataset/data/GCF_000006765.1/*.fna genomes/P_aeruginosa_PAO1.fna
cp genomes_raw/ncbi_dataset/data/GCF_000240185.1/*.fna genomes/K_pneumoniae_HS11286.fna
cp genomes_raw/ncbi_dataset/data/GCF_000005845.2/*.fna genomes/E_coli_K12_MG1655.fna

# 3. Count sequences per genome (chromosome + any plasmids)
grep -c ">" genomes/*.fna

# 4. Run AMRFinderPlus (--organism adds species-specific point-mutation screening)
amrfinder -n genomes/E_coli_K12_MG1655.fna    --organism Escherichia            --name E_coli_K12_MG1655    --threads 4 -o results/E_coli_K12_MG1655.tsv
amrfinder -n genomes/K_pneumoniae_HS11286.fna --organism Klebsiella_pneumoniae  --name K_pneumoniae_HS11286 --threads 4 -o results/K_pneumoniae_HS11286.tsv
amrfinder -n genomes/P_aeruginosa_PAO1.fna    --organism Pseudomonas_aeruginosa --name P_aeruginosa_PAO1    --threads 4 -o results/P_aeruginosa_PAO1.tsv
amrfinder -n genomes/S_maltophilia_K279a.fna                                    --name S_maltophilia_K279a  --threads 4 -o results/S_maltophilia_K279a.tsv

# 5. Number of hits per genome (each file has 1 header line)
wc -l results/*.tsv
