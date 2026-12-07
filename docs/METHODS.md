# Methods

## Study Design & Cohort Selection
Ten clinical *Klebsiella pneumoniae* paired-end Illumina whole-genome sequencing (WGS) datasets with linked BioSample antimicrobial susceptibility testing (AST) antibiograms (`antibiogram[filter]`) were programmatically curated from NCBI SRA and BioSample via E-utilities. The cohort comprises four phenotypically susceptible clinical isolates from the USA (`KP01`–`KP04`, 2023) and six international hospital multidrug-resistant (MDR; `KP07`, `KP08`, `KP10`) and carbapenem-resistant (`KP05`, `KP06`, `KP09`) isolates from Brazil, Egypt, Georgia, Serbia, Ukraine, and Zambia (2019–2022). Accessions and isolate metadata are cataloged in `data/metadata/sample_list.tsv`.

## Data Acquisition
Raw sequencing archives were retrieved using SRA Toolkit v3.4.1 (`prefetch` and `fasterq-dump --split-files --skip-technical`) and compressed with `pigz`. Raw read counts, length distributions, and estimated paired-end sequencing depth (assuming a 5.5 Mb genome) were validated in constant memory via `Bio.SeqIO.QualityIO.FastqGeneralIterator` (Python 3.10, BioPython).

## Quality Control & Read Trimming
Pre- and post-trim read quality, GC content, and adapter contamination were evaluated with FastQC and aggregated using MultiQC v1.35. Adapter removal and sliding-window quality trimming were performed with Trimmomatic v0.42 against a combined `TruSeq3-PE-2.fa` + `NexteraPE-PE.fa` adapter reference using the following parameters:

    ILLUMINACLIP:illumina_adapters.fa:2:30:10:8:keepBothReads
    LEADING:10
    TRAILING:10
    SLIDINGWINDOW:4:20
    MINLEN:50

## Coverage Normalization & De Novo Genome Assembly
To prevent de Bruijn graph error-bubble inflation from uneven sequencing depth and maintain reproducible execution within a 3 GB RAM ceiling, surviving paired reads were deterministically subsampled with `seqtk` v1.5 (`sample -s100`) to a target ~55–60× coverage (`1,100,000` pairs for 151 bp libraries; `1,350,000` pairs for 106–130 bp libraries). Subsampled reads were assembled *de novo* using SPAdes v4.3.0 (`--isolate`, `-t 4`, `-m 3`, `-k 21,33,55,77,99`); $k=127$ was omitted because pre-trimmed international libraries capped at 130 bp. Contigs `<500 bp` were excluded before computing total assembly length, contig count, N50, L50, largest contig, and GC% in BioPython.

## Antimicrobial Resistance Gene Detection
AMR determinants were annotated directly from assembled contigs using Resistance Gene Identifier (RGI) v6.0.8 (`--input_type contig --alignment_tool DIAMOND --clean --local`) against the Comprehensive Antibiotic Resistance Database (CARD) v4.0.2. Only **Perfect** (100% sequence identity and coverage) and **Strict** (curated bitscore or resistance-conferring SNP threshold) hits were retained; Loose hits were discarded. For downstream stratification, Antibiotic Resistance Ontology (ARO) terms detected in $\ge 9/10$ isolates were classified as core/intrinsic, and those in $\le 8/10$ isolates as accessory/acquired. Multi-class CARD `Drug Class` annotations were split on `"; "` prior to class-level tallying.

## Phylogenetic Analysis
The full-length *K. pneumoniae* reference *rpoB* coding sequence (4,029 bp) was extracted from RefSeq complete genome `GCF_000240185.1` (strain HS11286) using NCBI Datasets CLI (`--include cds`). Orthologous *rpoB* sequences were extracted from all 10 draft assemblies with BLAST+ `blastn` v2.16.0 (`-perc_identity 90 -qcov_hsp_perc 80`), aligned with MAFFT (`--auto`), and used for maximum-likelihood phylogenetic reconstruction in RAxML (`raxmlHPC-PTHREADS -f a -m GTRGAMMA -p 12345 -x 12345 -N 1000`).

## Statistical Analysis & Visualization
Downstream statistics and publication-grade figures (300 DPI PNG and vector SVG) were generated in an isolated R/Bioconductor environment (`environment_r.yml`; `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `ape`, `ggtree` v4.0.5, `svglite`) and Python (`pandas`, `seaborn` v0.13.2, `scipy` v1.15.2). Unique ARO counts between MDR/CRKP ($n = 6$) and susceptible ($n = 4$) groups were compared using a two-sided Wilcoxon rank-sum test (tie- and continuity-corrected asymptotic approximation in R, cross-checked against an exact permutation rank-sum test over all $\binom{10}{4} = 210$ group partitions). Binary genotype–phenotype associations (carbapenemase carriage vs. CRKP; acquired ESBL/carbapenemase carriage vs. MDR/CRKP) were evaluated with two-sided Fisher's exact tests ($\alpha = 0.05$).