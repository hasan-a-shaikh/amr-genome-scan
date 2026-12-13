# AMR Genome Scan: Finding Antimicrobial Resistance Genes in Bacterial Genomes

Screening four bacterial reference genomes for antimicrobial resistance (AMR) genes and point mutations with NCBI's **AMRFinderPlus**, then combining and visualising the results in Python.

This builds on my BSc Honours project, *Hunting for AMR and Antibiotic-Producing Bacteria in the Environment*, where I isolated *Stenotrophomonas maltophilia* and *Pseudomonas* sp. from soil and tested them phenotypically (AST). Here I look at the **genotype** side: which resistance genes these species carry in their DNA.

![AMR heatmap](amr_heatmap.png)

## Genomes

| Genome | RefSeq accession | Why it's included |
|---|---|---|
| *Stenotrophomonas maltophilia* K279a | GCF_000072485.1 | Species from my Honours project; known for intrinsic resistance |
| *Pseudomonas aeruginosa* PAO1 | GCF_000006765.1 | Genus from my Honours project; standard reference strain |
| *Klebsiella pneumoniae* HS11286 | GCF_000240185.1 | Carbapenem-resistant (KPC) clinical isolate |
| *Escherichia coli* K-12 MG1655 | GCF_000005845.2 | Lab strain, used as a negative control |

## Tools

- WSL Ubuntu, Miniforge (conda) with Bioconda
- AMRFinderPlus 4.2.7 (database 2026-10-29.1)
- NCBI Datasets CLI 18.42.0
- Python: pandas, matplotlib

## Pipeline

1. `run_amrfinder.sh` (Ubuntu): downloads the genomes with `datasets`, renames them and runs `amrfinder` on each. `--organism` is used where available so that species-specific resistance **point mutations** are also screened.
2. `combine_results.py` (Python): merges the four result files, labels each hit as **chromosome** or **plasmid** from the FASTA headers, flags partial hits and draws the heatmap.

```bash
conda activate amr
bash run_amrfinder.sh
python combine_results.py
```

## Results

| Genome | Hits | Chromosome | Plasmid |
|---|---|---|---|
| *K. pneumoniae* HS11286 | 24 | 6 | 18 |
| *P. aeruginosa* PAO1 | 5 | 5 | 0 |
| *S. maltophilia* K279a | 5 | 5 | 0 |
| *E. coli* K-12 MG1655 | 0 | 0 | 0 |

Full table: `amr_summary.csv`. Raw AMRFinderPlus output: `results/`.

## Interpretation

**_K. pneumoniae_ HS11286: multidrug resistant, mostly plasmid-borne**
- **blaKPC-2** (carbapenemase) is carried on a plasmid, as are the ESBL **blaCTX-M-14**, **blaTEM-1** and the 16S rRNA methyltransferase **rmtB1** (high-level resistance to most aminoglycosides). Plasmids can transfer between bacteria, which is why KPC spreads in hospitals.
- Chromosomal **gyrA S83I** and **parC S80I** point mutations explain fluoroquinolone resistance. These were only detected because the species-specific mutation screen was switched on.
- An **OmpK35** porin disruption reduces carbapenem entry and adds to the effect of KPC.
- **qacEΔ1** confers reduced susceptibility to quaternary ammonium disinfectants.
- Resistance spans 8 antibiotic classes.

**_S. maltophilia_ K279a: intrinsic resistance**
- **blaL1**, a metallo-β-lactamase that hydrolyses carbapenems, and **blaL2**, an extended-spectrum class A β-lactamase, plus three aminoglycoside-modifying enzymes. All are chromosomal.
- This matches the species' known intrinsic carbapenem resistance. No *sul* or *dfr* genes were found, consistent with co-trimoxazole usually being the treatment of choice.

**_P. aeruginosa_ PAO1: intrinsic resistome only**
- Five chromosomal genes: **blaPDC-1** (AmpC), **blaOXA-50**, **aph(3')-IIb**, **catB7** and **fosA**. No acquired resistance genes.

**_E. coli_ K-12 MG1655: no hits**
- The negative control behaved as expected.

## Limitations

- **Partial hits:** *sul1* (64% coverage), *dfrA12* (87%) and *aac(3)-IId* (81%) in *K. pneumoniae* only partly match the reference, so they may be truncated and non-functional.
- **Genotype is not phenotype:** finding a gene does not prove resistance. Gene expression, efflux pumps and permeability also matter, so results should be confirmed with AST, as in my Honours project.
- These are well-characterised reference genomes, not new clinical isolates.

## Files

| File | What it does |
|---|---|
| `run_amrfinder.sh` | Downloads genomes and runs AMRFinderPlus |
| `combine_results.py` | Combines results, labels chromosome/plasmid, draws the heatmap |
| `results/*.tsv` | Raw AMRFinderPlus output per genome |
| `amr_summary.csv` | All hits in one table |
| `amr_heatmap.png` | Hits by antibiotic class per genome |

Genome files are not stored in the repo; `run_amrfinder.sh` re-downloads them.
