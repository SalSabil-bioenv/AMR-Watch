# AMR-Watch: Genomic Surveillance of Antimicrobial Resistance in *Klebsiella pneumoniae*

**Author:** MD. Sal Sabil Anwar  
**Status:** Complete (`v1.0`)  
**Stack:** Bash · Python (BioPython, Pandas, Seaborn, SciPy) · R / Bioconductor (`ggplot2`, `ggtree`, `patchwork`) · SRA Toolkit · FastQC / MultiQC · Trimmomatic · seqtk · SPAdes · RGI / CARD · BLAST+ · MAFFT · RAxML

---

## Project Overview
AMR-Watch is an end-to-end, reproducible bacterial genomics pipeline characterizing antimicrobial resistance (AMR) determinants and phylogenetic relationships across **10 clinical *Klebsiella pneumoniae* isolates** (4 USA phenotypically susceptible baselines vs. 6 international hospital MDR/carbapenem-resistant isolates with BioSample AST antibiograms). The pipeline is tuned to run deterministically on consumer desktop hardware (Ryzen 5 2600, 8 GB RAM, WSL2).

---

## Key Results

| Metric | Result |
| :--- | :--- |
| **Isolates Analyzed** | 10 *K. pneumoniae* clinical WGS runs (4 Susceptible, 3 MDR, 3 CRKP) |
| **Post-Trim Read Survival** | Mean **86.76%** (range 83.28%–93.65%; 18.88M surviving pairs) |
| **Mean Assembly Size / GC%** | **5.60 Mb** (5.42–6.25 Mb) / **57.02%** (56.43%–57.36%) |
| **Mean Assembly N50 / Contigs** | **248.0 kb** (146.3–636.2 kb) / **99.9 contigs** (25–155, $\ge 500$ bp) |
| **Total AMR Hits (Perfect + Strict)** | **346 hits** across **75 unique CARD AROs** (24 core, 51 accessory) |
| **AMR Burden (MDR/CRKP vs. Susc.)** | Median **40.5** vs. **28.0** AROs (Wilcoxon $W = 24.0$, $p = 0.0136$; exact perm. $p = 0.0095$) |
| **Carbapenemase Concordance** | **3/3 CRKP** (`blaKPC-2` $\times 2$, `blaOXA-48` $\times 1$) vs. **0/7** non-CRKP (Fisher's $p = 0.0083$) |
| **ESBL / 16S RMT Drivers** | `blaCTX-M-15` (4/6 MDR/CRKP), `blaCTX-M-14` (1/6), `armA` (2/6), `rmtF` (1/6) |
| ***rpoB* Phylogeny (4,029 bp)** | 23 variable / 13 parsimony-informative sites; 3 supported clades ($\text{BS} \ge 91\%$) |

### Visual Highlights
![AMR Burden by Phenotype](results/figures/fig1_amr_by_phenotype.png)
![Assembly Quality Dashboard](results/figures/fig2_assembly_quality.png)
![AMR Gene Presence/Absence Matrix](results/figures/amr_heatmap.png)
![rpoB Maximum-Likelihood Phylogeny](results/figures/fig4_phylogeny.png)

---

## Repository Structure

```text
AMR-Watch/
├── README.md                                  # Project overview & key findings
├── environment.yml                            # NGS + Python Conda/Mamba stack (amr-watch)
├── environment_r.yml                          # R + Bioconductor stack (amr-r)
├── .gitignore                                 # Excludes FASTQs, assemblies, localDB, caches
├── data/
│   └── metadata/
│       ├── sample_list.tsv                    # Verified SRA accessions + AST phenotypes
│       └── rpoB_reference.fasta               # RefSeq GCF_000240185.1 rpoB (4,029 bp)
├── scripts/
│   ├── 01_download_data.sh                    # SRA Toolkit + pigz acquisition
│   ├── 02_qc_trim.sh                          # FastQC + Trimmomatic (TruSeq3+Nextera) + MultiQC
│   ├── 03_assembly.sh                         # seqtk normalization + SPAdes v4.3.0 --isolate
│   ├── 04_amr_detection.sh                    # RGI v6.0.8 (DIAMOND) + CARD v4.0.2
│   ├── 05_phylogeny.sh                        # MAFFT v7.526 + RAxML v8.2.13 (GTR+Gamma)
│   ├── 06_analysis.R                          # Statistical testing & ggplot2/ggtree figures
│   ├── 07_biopython_parse.py                  # O(1)-RAM FASTQ QC, N50/L50, RGI & BLAST parser
│   └── generate_notebooks.py                  # Reproducible notebook builder
├── notebooks/
│   ├── exploration.ipynb                      # Core vs. accessory resistome & clustering analysis
│   └── bioinformatics_tool_handbook.ipynb     # Operational reference of all tools, flags & edge cases
├── results/
│   ├── raw_read_stats.tsv
│   ├── trimmomatic_summary.tsv
│   ├── assembly_stats.tsv
│   ├── amr_statistical_summary.tsv
│   ├── amr/all_samples_AMR_genes.tsv
│   ├── phylogeny/RAxML_bipartitions.AMR_WATCH
│   └── figures/                               # 300 DPI PNG + vector SVG outputs
└── docs/
    ├── METHODS.md                             # Publication-style Methods & Materials
    └── RESULTS_SUMMARY.md                     # Detailed biological & statistical findings