# Results Summary — AMR-Watch

## 1. Sequencing & Read Quality Control
Across all 10 *Klebsiella pneumoniae* isolates (`21,788,459` total raw read pairs; mean `2,178,846` pairs/isolate), raw coverage was balanced between USA susceptible baselines (mean `101.6×`, range `82.0–114.8×`) and international MDR/CRKP hospital isolates (mean `103.2×`, range `76.6–114.2×`). Trimmomatic retained `18,881,888` surviving read pairs overall (**86.66%** pooled; per-sample mean **86.76%**, range **83.28%–93.65%**), exceeding the 80% QC threshold for every sample.

## 2. De Novo Assembly & Accessory Genome Signature
All 10 SPAdes v4.3.0 assemblies passed *K. pneumoniae* draft quality benchmarks (overall mean N50 = **248.0 kb**, range **146.3–636.2 kb**; contig counts **25–155** $\ge 500$ bp; mean GC = **57.02%**):

| Group | Isolates ($n$) | Genome Size (Mb) Mean (Range) | N50 (kb) Mean (Range) | GC% Mean (Range) | Unique AROs Mean (Range) |
| :--- | :---: | :--- | :--- | :--- | :--- |
| **Susceptible (USA)** | 4 | **5.44** (5.42–5.48) | **363.6** (179.7–636.2) | **57.32%** (57.26–57.36%) | **27.75** (26–29) |
| **MDR / CRKP (Intl)** | 6 | **5.71** (5.48–6.25) | **171.0** (146.3–208.5) | **56.83%** (56.43–57.15%) | **38.67** (32–43) |

MDR/CRKP assemblies were systematically larger (exact Mann–Whitney $p = 0.0190$), lower in GC% ($p = 0.0095$), and more fragmented than susceptible baselines—a signature consistent with multi-plasmid and insertion-sequence (e.g., IS26) carriage, as conjugative resistance plasmids typically exhibit lower GC (~50–53%) than the ~57.3% *K. pneumoniae* core chromosome. `KP05` (`SRR35795936`, Egypt CRKP) exhibited the largest assembly (**6.25 Mb**, **56.43% GC**, **43 AROs**), warranting downstream contamination/plasmid auditing (CheckM2/PlasmidFinder).

## 3. Resistome Architecture & Genotype–Phenotype Concordance
RGI v6.0.8 (CARD v4.0.2) identified **346 Perfect + Strict AMR hits** spanning **75 unique ARO terms**: **24 core/intrinsic AROs** ($\ge 9/10$ isolates; chromosomal RND/MFS/SMR efflux pumps, *fosA*, porins, and chromosomal *bla*SHV) and **51 accessory/acquired AROs** ($\le 8/10$ isolates).

* **AMR Burden Separation:** MDR/CRKP isolates carried significantly more unique AMR genes (median **40.5**, range **32–43**) than susceptible baselines (median **28.0**, range **26–29**; Wilcoxon rank-sum $W = 24.0$, tie/continuity-corrected $p = 0.0136$; exact permutation $p = 0.0095$).
* **Drug Class Landscape:** Splitting multi-class CARD entries showed predominance of **cephalosporin** (124 annotations), **penicillin $\beta$-lactam** (114), **fluoroquinolone** (105), **peptide / nonribosomal peptide** (90 each), **aminoglycoside** (72), **tetracycline** (71), and **carbapenem** (63) resistance determinants.
* **Priority Determinant Concordance:**
  * **Susceptible (`KP01`–`KP04`, USA):** Exclusively narrow-spectrum chromosomal `blaSHV` alleles (`SHV-1`, `SHV-26`, `SHV-207`) explaining intrinsic ampicillin resistance; **0/4** carried acquired ESBLs, carbapenemases, 16S rRNA methyltransferases, `AAC(6')-Ib`, or `qnr` genes.
  * **Carbapenem-Resistant (`KP05` Egypt, `KP06` Ukraine, `KP09` Serbia):** **3/3 (100%)** harbored an acquired carbapenemase (**`blaKPC-2`** in `KP05`/`KP06`; **`blaOXA-48`** in `KP09`) versus **0/7** non-CRKP isolates (Fisher's exact $p = 0.0083$). `KP05` and `KP06` also carried pan-aminoglycoside 16S rRNA methyltransferases (`armA` and `rmtF`, respectively).
  * **Non-CRKP MDR (`KP07` Brazil, `KP08` Georgia, `KP10` Zambia):** **3/3 (100%)** carried **`blaCTX-M-15`** (`KP07` co-harboring **`blaCTX-M-14`**), **`TEM-1`**, and **`AAC(6')-Ib10`** (plus `armA` in `KP08` and `QnrB1`/`QnrA1` in `KP07`/`KP10`), with **0/3** carbapenemases. Across all 10 isolates, acquired ESBL/carbapenemase carriage matched MDR/CRKP status perfectly (**6/6 vs. 0/4**, Fisher's exact $p = 0.0048$).

## 4. *rpoB* Phylogeny & Evolutionary Insights
All 10 full-length *rpoB* alignments (**4,029 bp**, zero gaps) contained **23 variable sites (0.57%)** and **13 parsimony-informative sites (0.32%)** (RAxML GTR+$\Gamma$ tree length = `0.006530`, $\alpha = 0.0200$, strong transition bias confirming purifying selection). Three terminal clades achieved strong bootstrap support ($\ge 91\%$):
1. **Clade 1 (`BS = 100%`):** `KP02` + `KP03` (USA, susceptible) share an identical *rpoB* sequence, identical assembly size (`5.42 Mb`), identical GC% (`57.33%`), and `SHV-1`, indicating probable clonal relatedness.
2. **Clade 2 (`BS = 99%`):** `KP08` (Georgia, MDR) + `KP09` (Serbia, CRKP) diverge by ~2 *rpoB* SNPs and share `blaCTX-M-15` + `AAC(6')-Ib10`, while `KP09` additionally acquired `blaOXA-48`—illustrating horizontal carbapenemase acquisition on a shared lineage background.
3. **Clade 3 (`BS = 91%`):** `KP05` (Egypt, CRKP), `KP06` (Ukraine, CRKP), and `KP07` (Brazil, MDR) share an identical *rpoB* allele across three continents (`KP05`/`KP06` both carrying `blaKPC-2`).

## 5. Limitations & Planned Analytical Upgrades
* **Batch & Geographic Confounding:** Susceptible isolates originated from USA clinical collections (2023) while MDR/CRKP isolates originated from international hospitals (2019–2022); larger geographically matched cohorts are required to decouple lineage structure from resistance burden.
* **Single-Locus Phylogenetic Ceiling:** Deep internal *rpoB* nodes showed low support (`BS = 44%–57%`) and identical alleles collapsed into polytomies. Core-genome SNP phylogenomics (`Snippy` $\rightarrow$ `Gubbins` recombination masking $\rightarrow$ `IQ-TREE 2`) and *KpSC*-specific typing (`Kleborate` for MLST/K-locus/virulence) are the recommended next-stage upgrades.
* **Cross-Species CARD Variant Mapping:** Chromosomal *gyrA* QRDR mutations in `KP05`, `KP08`, and `KP09` mapped to *Salmonella enterica* CARD variant models due to Enterobacterales homology; cross-validation with NCBI **AMRFinderPlus** (`-O Klebsiella_pneumoniae --plus`) is recommended for clinical reporting.