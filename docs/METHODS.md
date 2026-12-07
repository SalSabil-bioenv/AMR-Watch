# Methods

## Study Design & Cohort Selection
Ten clinical *Klebsiella pneumoniae* paired-end Illumina whole-genome sequencing (WGS) datasets with linked BioSample antimicrobial susceptibility testing (AST) antibiograms (`antibiogram[filter]`) were programmatically curated from NCBI Sequence Read Archive (SRA) and BioSample via E-utilities [1]. The cohort comprises four phenotypically susceptible clinical isolates from the USA (`KP01`–`KP04`, 2023) and six international hospital multidrug-resistant (MDR; `KP07`, `KP08`, `KP10`) and carbapenem-resistant (`KP05`, `KP06`, `KP09`) isolates from Brazil, Egypt, Georgia, Serbia, Ukraine, and Zambia (2019–2022). Accessions and isolate metadata are cataloged in `data/metadata/sample_list.tsv`.

## Data Acquisition
Raw sequencing archives were retrieved using SRA Toolkit v3.4.1 (`prefetch` and `fasterq-dump --split-files --skip-technical`) [1] and compressed with `pigz`. Raw read counts, length distributions, and estimated paired-end sequencing depth (assuming a 5.5 Mb genome) were validated in constant memory via `Bio.SeqIO.QualityIO.FastqGeneralIterator` in Biopython (Python 3.10) [2].

## Quality Control & Read Trimming
Pre- and post-trim read quality, GC content, and adapter contamination were evaluated with FastQC [3] and aggregated using MultiQC v1.35 [4]. Adapter removal and sliding-window quality trimming were performed with Trimmomatic v0.42 [5] against a combined `TruSeq3-PE-2.fa` + `NexteraPE-PE.fa` adapter reference using the following parameters:

    ILLUMINACLIP:illumina_adapters.fa:2:30:10:8:keepBothReads
    LEADING:10
    TRAILING:10
    SLIDINGWINDOW:4:20
    MINLEN:50

## Coverage Normalization & De Novo Genome Assembly
To prevent de Bruijn graph error-bubble inflation from uneven sequencing depth and maintain reproducible execution within a 3 GB RAM ceiling, surviving paired reads were deterministically subsampled with `seqtk` v1.5 (`sample -s100`) [6] to a target ~55–60× coverage (`1,100,000` pairs for 151 bp libraries; `1,350,000` pairs for 106–130 bp libraries). Subsampled reads were assembled *de novo* using SPAdes v4.3.0 (`--isolate`, `-t 4`, `-m 3`, `-k 21,33,55,77,99`) [7]; $k=127$ was omitted because pre-trimmed international libraries capped at 130 bp. Contigs `<500 bp` were excluded before computing total assembly length, contig count, N50, L50, largest contig, and GC% in Biopython [2].

## Antimicrobial Resistance Gene Detection
AMR determinants were annotated directly from assembled contigs using Resistance Gene Identifier (RGI) v6.0.8 (`--input_type contig --alignment_tool DIAMOND --clean --local`) against the Comprehensive Antibiotic Resistance Database (CARD) v4.0.2 [8], utilizing DIAMOND [9] for translated protein alignments. Only **Perfect** (100% sequence identity and coverage) and **Strict** (curated bitscore or resistance-conferring SNP threshold) hits were retained; Loose hits were discarded. For downstream stratification, Antibiotic Resistance Ontology (ARO) terms detected in $\ge 9/10$ isolates were classified as core/intrinsic, and those in $\le 8/10$ isolates as accessory/acquired. Multi-class CARD `Drug Class` annotations were split on `"; "` prior to class-level tallying.

## Phylogenetic Analysis
The full-length *K. pneumoniae* reference *rpoB* coding sequence (4,029 bp) was extracted from RefSeq complete genome `GCF_000240185.1` (strain HS11286) [10] using NCBI Datasets CLI (`--include cds`) [11]. Orthologous *rpoB* sequences were extracted from all 10 draft assemblies with BLAST+ `blastn` v2.16.0 (`-perc_identity 90 -qcov_hsp_perc 80`) [12], aligned with MAFFT (`--auto`) [13], and used for maximum-likelihood phylogenetic reconstruction in RAxML (`raxmlHPC-PTHREADS -f a -m GTRGAMMA -p 12345 -x 12345 -N 1000`) [14].

## Statistical Analysis & Visualization
Downstream statistics and publication-grade figures (300 DPI PNG and vector SVG) were generated in an isolated R/Bioconductor environment (`environment_r.yml`) using R [15], `ggplot2` [16], `dplyr`, `tidyr`, `patchwork`, `ape` [17], `ggtree` v4.0.5 [18, 19], and `svglite`, alongside Python packages `pandas`, `seaborn` v0.13.2 [20], and `scipy` v1.15.2 [21]. Unique ARO counts between MDR/CRKP ($n = 6$) and susceptible ($n = 4$) groups were compared using a two-sided Wilcoxon rank-sum test (tie- and continuity-corrected asymptotic approximation in R, cross-checked against an exact permutation rank-sum test over all $\binom{10}{4} = 210$ group partitions). Binary genotype–phenotype associations (carbapenemase carriage vs. CRKP; acquired ESBL/carbapenemase carriage vs. MDR/CRKP) were evaluated with two-sided Fisher's exact tests ($\alpha = 0.05$).

## References
1. Leinonen R, Sugawara H, Shumway M; International Nucleotide Sequence Database Collaboration. The Sequence Read Archive. *Nucleic Acids Research*. 2011;39(Database issue):D19–D21.
2. Cock PJA, Antao T, Chang JT, Chapman BA, Cox CJ, Dalke A, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009;25(11):1422–1423.
3. Andrews S. FastQC: A Quality Control Tool for High Throughput Sequence Data. Babraham Bioinformatics. 2010. Available from: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
4. Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics*. 2016;32(19):3047–3048.
5. Bolger AM, Lohse M, Usadel B. Trimmomatic: a flexible trimmer for Illumina sequence data. *Bioinformatics*. 2014;30(15):2114–2120.
6. Li H. seqtk: Toolkit for processing sequences in FASTA/Q formats. GitHub repository. Available from: https://github.com/lh3/seqtk
7. Prjibelski A, Antipov D, Meleshko D, Lapidus A, Korobeynikov A. Using SPAdes de novo assembler. *Current Protocols in Bioinformatics*. 2020;70(1):e102.
8. Alcock BP, Huynh W, Chalil R, Smith KW, Raphenya AR, Wlodarski MA, et al. CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research*. 2023;51(D1):D690–D699.
9. Buchfink B, Reuter K, Drost H-G. Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*. 2021;18(4):366–368.
10. Liu P, Li P, Jiang X, Bi D, Xie Y, Tai C, et al. Complete genome sequence of *Klebsiella pneumoniae* subsp. *pneumoniae* HS11286, a multidrug-resistant strain isolated from human sputum. *Journal of Bacteriology*. 2012;194(7):1841–1842.
11. O'Leary NA, Cox E, Holmes JB, Anderson WR, Falk R, Hem V, et al. Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Scientific Data*. 2024;11:732.
12. Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. BLAST+: architecture and applications. *BMC Bioinformatics*. 2009;10:421.
13. Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Molecular Biology and Evolution*. 2013;30(4):772–780.
14. Stamatakis A. RAxML version 8: a tool for phylogenetic analysis and post-analysis of large phylogenies. *Bioinformatics*. 2014;30(9):1312–1313.
15. R Core Team. *R: A Language and Environment for Statistical Computing*. R Foundation for Statistical Computing, Vienna, Austria. Available from: https://www.R-project.org/
16. Wickham H. *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.). Springer-Verlag New York; 2016.
17. Paradis E, Schliep K. ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics*. 2019;35(3):526–528.
18. Yu G, Smith DK, Zhu H, Guan Y, Lam TT-Y. ggtree: an R package for visualization and annotation of phylogenetic trees with their covariates and other associated data. *Methods in Ecology and Evolution*. 2017;8(1):28–36.
19. Xu S, Dai Z, Guo P, Fu X, Liu S, Zhou L, et al. ggtreeExtra: Compact visualization of richly annotated phylogenetic data. *Molecular Biology and Evolution*. 2021;38(9):4039–4042. doi:10.1093/molbev/msab166.
20. Waskom ML. seaborn: statistical data visualization. *Journal of Open Source Software*. 2021;6(60):3021.
21. Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, Cournapeau D, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods*. 2020;17(3):261–272.