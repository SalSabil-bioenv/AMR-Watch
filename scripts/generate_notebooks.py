#!/usr/bin/env python3
"""
Generate AMR-Watch Jupyter Notebooks:
  1. notebooks/bioinformatics_tool_handbook.ipynb  (Study & Reference Handbook)
  2. notebooks/exploration.ipynb                   (Interactive Cohort Resistome Analysis)
"""
import os
import nbformat as nbf

os.makedirs("notebooks", exist_ok=True)


def md(text):
    return nbf.v4.new_markdown_cell(text.strip())


def code(text):
    return nbf.v4.new_code_cell(text.strip())


# ==============================================================================
# NOTEBOOK 1: BIOINFORMATICS TOOL & FUNCTION HANDBOOK
# ==============================================================================
nb1 = nbf.v4.new_notebook()
nb1.metadata["kernelspec"] = {
    "display_name": "Python 3",
    "language": "python",
    "name": "python3",
}

nb1.cells = [
    md("""# Bioinformatics Tool & Function Reference Handbook (AMR-Watch)

**Scope:** Advanced operational reference covering NGS data acquisition, QC, *de novo* bacterial assembly, antimicrobial resistance (AMR) genotyping, phylogenetics, and statistical visualization—grounded in the exact tools, edge cases, and hardware constraints (`Ryzen 5 2600`, `8 GB RAM`, `WSL2 + SATA HDD`) encountered during the *Klebsiella pneumoniae* AMR-Watch pipeline.

**How to use this notebook:** Use the algorithmic and CLI reference tables as study notes, and run the embedded Python cells to verify installed binaries and inspect live outputs in `../results/`."""),

    code("""# Live environment & binary version audit
import shutil

tools = [
    "prefetch", "fasterq-dump", "datasets", "fastqc", "multiqc",
    "trimmomatic", "seqtk", "pigz", "spades.py", "bwa", "samtools",
    "rgi", "diamond", "blastn", "mafft", "raxmlHPC-PTHREADS",
]

print(f"{'Tool':<20} {'Resolved Path'}")
print("-" * 75)
for t in tools:
    p = shutil.which(t)
    print(f"{t:<20} {p if p else 'NOT IN CURRENT ENV (R tools live in amr-r)'}")"""),

    md("""---
## 1. Data Acquisition & Public Repository APIs

| Tool / Database | Underlying Engine | Core Command / Function | Where to Use & Edge Cases |
| :--- | :--- | :--- | :--- |
| **NCBI E-Utilities (`requests` / `entrez-direct`)** | Entrez REST API (`esearch`, `elink`, `efetch`) querying SRA & BioSample XML/JSON indices. | `esearch` -> `elink` (`biosample_sra`) -> `efetch (rettype=runinfo)` | **Use:** Cohort curation with real phenotypic AST antibiograms (`antibiogram[filter]`).<br>**Edge Case:** `entrez-direct` + OpenSSL 3.6 can abort with `curl: (56) unexpected eof` on HTTP/1.0; querying E-Utilities over HTTP/1.1 via Python `requests` avoids this. Resolve BioSamples to SRA via `elink`, never `[Accession]` in `db=sra`. |
| **SRA Toolkit (`prefetch`, `fasterq-dump`)** | Pulls compressed `.sra` objects over HTTPS; multi-threaded C++ extraction to FASTQ. | `prefetch <SRR> --max-size 2G`<br>`fasterq-dump <SRR>.sra --split-files --skip-technical -e 4 --mem 1500MB` | **Use:** Raw paired-end NGS read retrieval.<br>**Edge Case:** Redirect `/repository/user/main/public/root` via `vdb-config` off `C:` onto data drive. Delete `.sra` caches immediately after `pigz` compression. |
| **NCBI Datasets CLI (`datasets`)** | Protobuf/REST genomic retrieval backend. | `datasets download genome accession GCF_000240185.1 --include cds` | **Use:** Downloading verified RefSeq reference genomes and CDS sets.<br>**Edge Case:** Most bacterial records lack active `datasets download gene` entries; pull the RefSeq genome CDS archive (`cds_from_genomic.fna`) and filter by `[protein=...]` + expected CDS length (e.g., `rpoB` ~4,029 bp vs `rpoC` ~4,224 bp). |
| **NCBI Pathogen Detection / MicroBIGG-E** | Automated clinical surveillance index linking SRA isolates, AMRFinderPlus genotypes, and MIC/disk AST panels. | Web / BigQuery / BioSample `antibiogram[filter]` | **Use:** Building balanced MDR vs. susceptible cohorts with grounded phenotypic labels rather than inferring phenotypes from free-text titles. |"""),

    md("""---
## 2. Quality Control, Adapter Trimming & Coverage Normalization

| Tool | Algorithmic Mechanism | Critical Flags & Math | Where to Use & Edge Cases |
| :--- | :--- | :--- | :--- |
| **FastQC (v0.13.0)** | Streaming per-cycle Phred score, GC distribution, k-mer overrepresentation, and adapter scan. | `fastqc *.fq.gz --outdir out/ -d $TMPDIR -t 4 --memory 512` | **Use:** Pre- and post-trim diagnostics.<br>**Edge Cases:** (1) Per-base sequence bias at cycles 1–12 is normal for Nextera tagmentation. (2) High bacterial depth (>80x) triggers false "Sequence Duplication" warnings. (3) Avoid `--extract` on WSL2/9P HDDs to prevent thousands of small-file writes. |
| **MultiQC (v1.35)** | Regex log parser aggregating >100 bioinformatics tools into interactive HTML. | `multiqc results/fastqc/post_trim -o report/ --force` | **Use:** Batch outlier detection (e.g., bimodal GC peak indicating cross-species contamination away from ~57% *K. pneumoniae* GC). |
| **Trimmomatic (v0.42)** | Palindrome-mode adapter alignment + sliding-window quality trimmer (Java). | `ILLUMINACLIP:adapters.fa:2:30:10:8:keepBothReads`<br>`LEADING:10 TRAILING:10 SLIDINGWINDOW:4:20 MINLEN:50` | **Parameter Math:** `2:30:10` = max 2 seed mismatches, palindrome threshold 30 (~50 bp), simple clip 10 (~17 bp). Concatenate `TruSeq3-PE-2.fa` + `NexteraPE-PE.fa` for multi-BioProject cohorts. Cap JVM via `_JAVA_OPTIONS="-Xmx2G"`.<br>**Modern Swap:** **`fastp`** (C++) runs QC + auto-adapter detection + poly-G trimming in a single pass. |
| **seqtk (v1.5)** | Ultra-fast single-pass C sequence toolkit. | `seqtk sample -s100 R1.fq.gz 1100000 \| pigz -p 4 > sub_1.fq.gz` | **Use:** Deterministic read downsampling prior to *de novo* assembly.<br>**Edge Case:** Identical `-s` seed on R1 and R2 is mandatory to preserve mate pairing. Downsampling >100x reads to ~55–60x prevents de Bruijn graph error-bubble inflation and OOM kills on 8 GB hosts. |
| **pigz (v2.8)** | Parallel multi-threaded gzip implementation. | `pigz -p 4 -f file.fastq` / `pigz -t -p 4 *.gz` | **Use:** Fast compression and post-outage CRC integrity auditing (`-t`). |"""),

    md("""---
## 3. De Novo Genome Assembly & Alignment

| Tool | Algorithmic Mechanism | Critical Flags | Where to Use & Edge Cases |
| :--- | :--- | :--- | :--- |
| **SPAdes (v4.3.0)** | Multi-$k$ iterative **de Bruijn graph** assembler + ExSPAnder repeat resolution. Small $k$ bridges low-coverage regions; large $k$ resolves repeats. | `spades.py -1 R1 -2 R2 -o out/ -t 4 -m 3 --isolate -k 21,33,55,77,99 --tmp-dir $TMPDIR` | **Use:** Short-read bacterial isolate assembly (`--meta` for metagenomes, `--plasmid` for circular plasmid graphs).<br>**Edge Cases:** (1) Max $k$ must be odd and strictly `< read_length` (drop `k=127` when pre-trimmed SRA reads cap at 130 bp / mean 106 bp). (2) Use `--isolate` over `--careful` for >30x isolates to cut peak RAM. (3) Purge `K*` graph dirs post-run on HDDs. |
| **BWA-MEM & SAMtools** | Burrows-Wheeler Transform / FM-index maximal exact match (MEM) aligner + binary BAM indexing/depth. | `bwa mem -t 4 contigs.fa R1 R2 \| samtools sort -o aln.bam`<br>`samtools depth aln.bam` | **Use:** Reference-guided variant calling and per-contig coverage profiling (2x–10x elevated depth on circular contigs flags multi-copy resistance plasmids). |
| **QUAST / CheckM2** *(Next-step upgrade)* | Reference-guided misassembly detection (QUAST); ML single-copy marker completeness & contamination estimation (CheckM2). | `quast.py *_contigs.fasta -o quast_out/`<br>`checkm2 predict -i assemblies/ -o checkm2_out/` | **Use:** Auditing abnormally large assemblies (e.g., `SRR35795936` at 6.25 Mb / 56.43% GC) to distinguish genuine multi-plasmid carriage from cross-species contamination. |"""),

    md("""---
## 4. Antimicrobial Resistance (AMR) Detection & Genotyping

| Tool / Database | Detection Logic | Core Command & Cutoffs | Where to Use & Edge Cases |
| :--- | :--- | :--- | :--- |
| **RGI (v6.0.8) + CARD (v4.0.2)** | Curated **Antibiotic Resistance Ontology (ARO)** combining **Protein Homolog** bitscore models (acquired genes: *bla*KPC, *bla*NDM, *bla*CTX-M) and **Protein Variant** SNP models (*gyrA*, *parC*, *ompK36*). | `rgi load --card_json card.json --local`<br>`rgi main -i contigs.fa -o out -t contig -a DIAMOND -n 4 --clean --local` | **Cutoffs:** Retain **Perfect** (100% identity/coverage) + **Strict** (curated bitscore/SNP); discard **Loose** (distant paralog noise).<br>**Edge Cases:** (1) RGI v6.0.8 uses `-n` (not `--num_threads`). (2) `localDB/` resolves relative to CWD. (3) Intrinsic chromosomal pumps (*oqxAB*, *acrAB*, *kpnEF*, *fosA*, chromosomal *bla*SHV) produce ~26–29 baseline hits in pan-susceptible *K. pneumoniae*. |
| **AMRFinderPlus** *(NCBI Upgrade)* | Hidden Markov Models (HMMs) + exact allele matching against NCBI's Reference Gene Catalog. | `amrfinder -n contigs.fa -O Klebsiella_pneumoniae --plus` | **Use:** Cross-validating RGI calls with reduced chromosomal efflux-pump noise and species-specific point-mutation tables. |
| **Kleborate** *(Species Gold Standard)* | Dedicated *K. pneumoniae* Species Complex (KpSC) genotyping suite. | `kleborate -a *_contigs.fasta -o kleborate.tsv --all` | **Use:** Species confirmation (*K. pneumoniae* vs *K. variicola*/*K. quasipneumoniae*), 7-gene MLST (e.g., ST258, ST11, ST307), capsule K/O typing (`Kaptive`), virulence score (0–5), and resistance score (0–3). |"""),

    md("""---
## 5. Sequence Extraction, Alignment & Phylogenetics

| Tool | Algorithmic Mechanism | Core Command & Key Flags | Where to Use & Edge Cases |
| :--- | :--- | :--- | :--- |
| **BLAST+ (`blastn` v2.16.0)** | Seed-and-extend local alignment (`megablast` word=28 default; `blastn` word=11). | `blastn -query ref.fa -subject contigs.fa -outfmt 5 -perc_identity 90 -qcov_hsp_perc 80` | **Use:** Extracting housekeeping or virulence loci from draft contigs.<br>**Edge Case:** Always verify extracted HSP length matches reference (~4,029 bp for *rpoB*) so contig breaks do not introduce giant terminal alignment gaps. |
| **MAFFT (v7.526)** | Fast Fourier Transform (FFT) homologous block detection + progressive/iterative refinement (`L-INS-i` for <200 seqs via `--auto`). | `mafft --auto --thread 4 in.fa > aligned.fa` | **Use:** Nucleotide or protein MSA.<br>**Edge Case:** Avoid `--adjustdirection` if `blastn` already strand-oriented `hsp.sbjct`; `_R_` prefixes break downstream `ggtree` tip joins. |
| **RAxML (v8.2.13)** | Maximum-Likelihood tree inference under **GTR+$\Gamma$** using NNI/SPR topology search + rapid bootstrapping. | `raxmlHPC-PTHREADS -f a -m GTRGAMMA -p 12345 -x 12345 -N 1000 -s aln.fa -n RUN -T 4` | **Interpretation:** Bootstrap $\ge 70\%$ = moderate support; $\ge 95\%$ = strong. Low $\alpha$ (0.02) reflects strong purifying selection on coding loci. Identical alleles collapse to `1e-6` branch floors (polytomies).<br>**Publication Upgrade:** Core-genome SNP alignment (`Snippy` -> `Gubbins` recombination masking -> **`IQ-TREE 2`** `-m MFP -bb 1000`). |"""),

    md("""---
## 6. Programmatic Parsing, Statistics & Publication Graphics

| Tool / Library | Functional Role | Critical Patterns & Functions | Pitfalls & Best Practices |
| :--- | :--- | :--- | :--- |
| **BioPython (`FastqGeneralIterator`, `SeqIO`, `AlignIO`, `NCBIXML`)** | Streaming sequence & alignment parsing in Python. | `FastqGeneralIterator(gzip.open(f, 'rt'))` | **Critical:** Never call `list(SeqIO.parse(..., 'fastq'))` on multi-GB WGS runs—use `FastqGeneralIterator` for $\mathcal{O}(1)$ RAM streaming without Phred decoding overhead. |
| **Pandas + Seaborn** | Tabular aggregation, pivot matrices, hierarchical clustering heatmaps. | `df.pivot_table(...)`, `sns.clustermap(..., metric='jaccard')` | **Tip:** Split CARD's semicolon-delimited `Drug Class` (`str.split('; ')` + `.explode()`) before counting classes so multi-drug efflux pumps do not create fragmented labels. |
| **R (`dplyr`, `tidyr`, `ggplot2`, `patchwork`, `ape`, `ggtree`, `svglite`)** | Non-parametric inference, multi-panel publication plots, phylogenetic annotation (Bioconductor). | `read.delim(..., check.names=FALSE)`<br>`separate_rows(\`Drug Class\`, sep=';\\\\s*')`<br>`ggtree(tree) %<+% meta` | **Edge Cases:** (1) Isolate R in its own Conda env (`amr-r`) using precompiled Bioconda/conda-forge binaries. (2) Always pass `check.names=FALSE` so `"Drug Class"` is not mangled to `Drug.Class`. (3) `%<+%` joins strictly on column 1 of `meta`. (4) When ties exist in small-$n$ Wilcoxon tests, R falls back to continuity-corrected normal approximation; report both asymptotic and exact permutation $p$-values. |"""),

    code("""# Reusable BioPython + Pandas audit snippet on live AMR-Watch outputs
import pandas as pd
from Bio import AlignIO

asm = pd.read_csv("../results/assembly_stats.tsv", sep="\\t")
display(asm)

aln = AlignIO.read("../results/phylogeny/rpoB_aligned.fasta", "fasta")
var_sites = sum(
    len({c for c in aln[:, i].upper() if c in "ACGT"}) > 1
    for i in range(aln.get_alignment_length())
)
print(f"rpoB alignment: {len(aln)} taxa x {aln.get_alignment_length()} bp | {var_sites} variable sites")"""),
]

with open("notebooks/bioinformatics_tool_handbook.ipynb", "w", encoding="utf-8") as f:
    nbf.write(nb1, f)
print("OK: Generated notebooks/bioinformatics_tool_handbook.ipynb")


# ==============================================================================
# NOTEBOOK 2: INTERACTIVE COHORT EXPLORATION (PHASE 6.2)
# ==============================================================================
nb2 = nbf.v4.new_notebook()
nb2.metadata["kernelspec"] = {
    "display_name": "Python 3",
    "language": "python",
    "name": "python3",
}

nb2.cells = [
    md("""# AMR-Watch: Interactive Resistome & Cohort Exploration

Exploratory analysis of 10 *Klebsiella pneumoniae* clinical isolates (4 USA susceptible vs. 6 international MDR/CRKP) processed through **FastQC / Trimmomatic -> SPAdes v4.3.0 -> RGI v6.0.8 (CARD v4.0.2) -> MAFFT / RAxML**."""),

    code("""import warnings
from itertools import combinations
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu, spearmanr, rankdata

warnings.filterwarnings("ignore")
sns.set_theme(style="whitegrid", palette="Set2")

amr = pd.read_csv("../results/amr/all_samples_AMR_genes.tsv", sep="\\t")
meta = pd.read_csv("../data/metadata/sample_list.tsv", sep="\\t")
asm = pd.read_csv("../results/assembly_stats.tsv", sep="\\t")
trim = pd.read_csv("../results/trimmomatic_summary.tsv", sep="\\t")

amr = amr.merge(meta, left_on="sample", right_on="SRR_accession", how="left")
amr["mdr_group"] = np.where(amr["resistance_phenotype"] == "susceptible", "Susceptible", "MDR/CRKP")

print(f"Loaded {len(amr)} Perfect+Strict AMR hits across {amr['sample'].nunique()} isolates ({amr['Best_Hit_ARO'].nunique()} unique AROs).")
display(meta)"""),

    md("""## 1. Core (Intrinsic) vs. Accessory (Acquired) Resistome Stratification
Wild-type *K. pneumoniae* constitutively carries chromosomal efflux systems (*acrAB*, *oqxAB*, *kpnEFGH*), *fosA*, porin variants, and chromosomal *bla*SHV. Genes present in $\\ge 9/10$ isolates are classified here as **core/intrinsic**; genes present in $\\le 8/10$ isolates represent the **accessory/acquired** resistome driving clinical MDR/CRKP phenotypes."""),

    code("""gene_prev = (
    amr.groupby("Best_Hit_ARO")["sample"]
    .nunique()
    .reset_index(name="n_isolates")
    .sort_values(["n_isolates", "Best_Hit_ARO"], ascending=[False, True])
)
gene_prev["resistome_tier"] = np.where(
    gene_prev["n_isolates"] >= 9, "Core / Intrinsic (>=9/10)", "Accessory / Acquired (<=8/10)"
)
print(gene_prev["resistome_tier"].value_counts().to_string())

amr_tiered = amr.merge(gene_prev[["Best_Hit_ARO", "resistome_tier"]], on="Best_Hit_ARO", how="left")
tier_counts = (
    amr_tiered.groupby(["isolate_id", "sample", "country", "resistance_phenotype", "mdr_group", "resistome_tier"])["Best_Hit_ARO"]
    .nunique()
    .unstack(fill_value=0)
    .reset_index()
)
tier_counts["Total_ARO"] = tier_counts.filter(like="Core").sum(axis=1) + tier_counts.filter(like="Accessory").sum(axis=1)
display(tier_counts.sort_values("Total_ARO", ascending=False))"""),

    md("""## 2. High-Priority Clinical Resistance Determinants (Carbapenemases, ESBLs, AMEs, PMQR, Colistin)"""),

    code("""priority_pattern = r"KPC|NDM|OXA-48|OXA-181|OXA-232|VIM|IMP|CTX-M|TEM|SHV|mcr|qnr|aac\\(6'|rmt|armA|gyrA|parC|ompK36"
priority = amr[amr["Best_Hit_ARO"].str.contains(priority_pattern, case=False, na=False)]

priority_summary = (
    priority.groupby(["isolate_id", "country", "resistance_phenotype"])["Best_Hit_ARO"]
    .apply(lambda s: ", ".join(sorted(s.unique())))
    .reset_index(name="Key_AMR_Determinants")
)
pd.set_option("display.max_colwidth", None)
display(priority_summary)"""),

    md("""## 3. Top 20 Most Frequent AMR Genes & Split Drug-Class Distribution"""),

    code("""top20 = gene_prev.head(20).set_index("Best_Hit_ARO")["n_isolates"]

fig, ax = plt.subplots(figsize=(11, 6))
top20.sort_values().plot(kind="barh", ax=ax, color=sns.color_palette("viridis", len(top20)))
ax.set_title("Top 20 Most Prevalent CARD ARO Terms Across Cohort (n = 10)", fontweight="bold")
ax.set_xlabel("Number of Isolates Carrying Gene")
ax.set_ylabel("CARD ARO Term")
ax.set_xlim(0, 10.8)
plt.tight_layout()
plt.savefig("../results/figures/top20_genes.png", dpi=300, bbox_inches="tight")
plt.show()

dc = (
    amr[["sample", "mdr_group", "Best_Hit_ARO", "Drug Class"]]
    .dropna(subset=["Drug Class"])
    .assign(Drug_Class=lambda d: d["Drug Class"].str.split(r";\\s*"))
    .explode("Drug_Class")
)
top_dc = dc["Drug_Class"].value_counts().head(12)

fig, ax = plt.subplots(figsize=(10, 5.5))
top_dc.sort_values().plot(kind="barh", ax=ax, color=sns.color_palette("rocket_r", len(top_dc)))
ax.set_title("Top 12 Antibiotic Drug Classes Across All Detected AMR Hits", fontweight="bold")
ax.set_xlabel("Total Hit Annotations (Split Multi-Class Entries)")
ax.set_ylabel("Drug Class")
plt.tight_layout()
plt.savefig("../results/figures/drug_class_breakdown.png", dpi=300, bbox_inches="tight")
plt.show()"""),

    md("""## 4. Accessory Resistome Jaccard Clustermap & Genome-Size Correlation"""),

    code("""acc_df = amr_tiered[amr_tiered["resistome_tier"].str.startswith("Accessory")].copy()
acc_df["label"] = acc_df["isolate_id"] + " | " + acc_df["country"] + " (" + acc_df["resistance_phenotype"] + ")"

pivot_acc = acc_df.pivot_table(
    index="label",
    columns="Best_Hit_ARO",
    values="Cut_Off",
    aggfunc=lambda x: 1,
    fill_value=0,
)

if len(pivot_acc) >= 2 and pivot_acc.shape[1] >= 2:
    cg = sns.clustermap(
        pivot_acc,
        metric="jaccard",
        method="average",
        cmap="YlOrRd",
        linewidths=0.3,
        linecolor="#dddddd",
        figsize=(max(14, pivot_acc.shape[1] * 0.35), 6.5),
        cbar_pos=(0.02, 0.82, 0.02, 0.14),
    )
    cg.fig.suptitle("Accessory / Acquired Resistome Clustering (Jaccard Distance)", y=1.02, fontweight="bold")
    cg.savefig("../results/figures/accessory_amr_clustermap.png", dpi=300, bbox_inches="tight")
    plt.show()

merged = (
    asm.merge(meta, left_on="sample", right_on="SRR_accession")
    .merge(amr.groupby("sample")["Best_Hit_ARO"].nunique().reset_index(name="unique_aro"), on="sample")
)
merged["mdr_group"] = np.where(merged["resistance_phenotype"] == "susceptible", "Susceptible", "MDR/CRKP")

rho_size, p_size = spearmanr(merged["genome_size_Mb"], merged["unique_aro"])
rho_gc, p_gc = spearmanr(merged["GC_percent"], merged["unique_aro"])
print(f"Spearman (Genome Size Mb vs Unique AROs): rho = {rho_size:.3f}, p = {p_size:.4f}")
print(f"Spearman (GC% vs Unique AROs):            rho = {rho_gc:.3f}, p = {p_gc:.4f}")

mdr_vals = merged[merged["mdr_group"] == "MDR/CRKP"]["unique_aro"].tolist()
susc_vals = merged[merged["mdr_group"] == "Susceptible"]["unique_aro"].tolist()
res_asym = mannwhitneyu(mdr_vals, susc_vals, alternative="two-sided", method="asymptotic", use_continuity=True)

ranks = rankdata(mdr_vals + susc_vals)
obs_r = sum(ranks[:len(mdr_vals)])
all_r = [sum(c) for c in combinations(ranks, len(mdr_vals))]
mean_r = np.mean(all_r)
p_perm = sum(abs(r - mean_r) >= abs(obs_r - mean_r) - 1e-12 for r in all_r) / len(all_r)
print(f"Wilcoxon rank-sum (asymptotic tie+continuity, matches R): W = {res_asym.statistic:.1f}, p = {res_asym.pvalue:.4f}")
print(f"Exact permutation rank-sum (accounting for ties):         p = {p_perm:.4f}")"""),
]

with open("notebooks/exploration.ipynb", "w", encoding="utf-8") as f:
    nbf.write(nb2, f)
print("OK: Generated notebooks/exploration.ipynb")