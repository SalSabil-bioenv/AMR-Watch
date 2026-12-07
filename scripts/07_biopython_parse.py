#!/usr/bin/env python3
"""
AMR-Watch: Master parsing and analysis script (hardware-optimized)
Covers: download validation, trimming QC, assembly stats, AMR aggregation, rpoB extraction
"""

import os
import re
import gzip
import subprocess
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from Bio.Blast import NCBIXML

sns.set_theme(style="whitegrid", palette="Set2")


# =========================================================
# SECTION 1: Validate Downloads (O(1) RAM via FastqGeneralIterator)
# =========================================================
def validate_downloads(raw_dir="data/raw", genome_size_bp=5_500_000):
    """Stream R1 FASTQ files to report read pairs, length distribution, and est. PE coverage."""
    fastq_files = sorted([f for f in os.listdir(raw_dir) if f.endswith("_1.fastq.gz")])
    if not fastq_files:
        print("WARNING: No *_1.fastq.gz files found in", raw_dir)
        return None

    rows = []
    print(f"\n{'Sample':<15} {'Read Pairs':>12} {'Mean Len':>10} {'Min-Max':>10} {'Est. Cov (PE)':>14}")
    print("-" * 65)

    for fq in fastq_files:
        sample = fq.replace("_1.fastq.gz", "")
        path = os.path.join(raw_dir, fq)
        count = 0
        total_bp = 0
        min_len = float("inf")
        max_len = 0

        with gzip.open(path, "rt") as handle:
            for _, seq, _ in FastqGeneralIterator(handle):
                l = len(seq)
                count += 1
                total_bp += l
                if l < min_len:
                    min_len = l
                if l > max_len:
                    max_len = l

        mean_len = total_bp / count if count else 0.0
        est_cov = (2.0 * total_bp) / genome_size_bp if count else 0.0
        min_len = 0 if count == 0 else min_len

        print(f"{sample:<15} {count:>12,} {mean_len:>10.1f} {f'{min_len}-{max_len}':>10} {est_cov:>13.1f}x")
        rows.append({
            "sample": sample,
            "read_pairs": count,
            "mean_read_len": round(mean_len, 1),
            "min_read_len": min_len,
            "max_read_len": max_len,
            "est_raw_coverage_x": round(est_cov, 1),
        })

    os.makedirs("results", exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv("results/raw_read_stats.tsv", sep="\t", index=False)
    print("\nOK: Saved results/raw_read_stats.tsv")
    return df


# =========================================================
# SECTION 2: Parse Trimmomatic Logs
# =========================================================
def parse_trimmomatic_logs(trim_dir="data/trimmed"):
    """Parse Trimmomatic output logs and flag samples with <80% survival."""
    if not os.path.isdir(trim_dir):
        print("WARNING: Trimmed directory not found:", trim_dir)
        return None

    logs = sorted([f for f in os.listdir(trim_dir) if f.endswith("_trimmomatic.log")])
    if not logs:
        print("WARNING: No Trimmomatic logs found.")
        return None

    summary = []
    for log in logs:
        sample = log.replace("_trimmomatic.log", "")
        with open(os.path.join(trim_dir, log)) as f:
            content = f.read()
        match = re.search(
            r"Input Read Pairs: (\d+).*Both Surviving: (\d+) \(([0-9.]+)%\)",
            content,
            re.DOTALL,
        )
        if match:
            summary.append({
                "sample": sample,
                "input_pairs": int(match.group(1)),
                "surviving_pairs": int(match.group(2)),
                "survival_rate": float(match.group(3)),
            })

    df = pd.DataFrame(summary)
    print("\n=== Trimmomatic Summary ===")
    print(df.to_string(index=False))
    df.to_csv("results/trimmomatic_summary.tsv", sep="\t", index=False)

    low = df[df["survival_rate"] < 80.0]
    if not low.empty:
        print("\nWARNING: Samples with <80% paired read survival:")
        print(low[["sample", "survival_rate"]].to_string(index=False))
    else:
        print("\nOK: All samples exceeded 80% paired read survival.")
    return df


# =========================================================
# SECTION 3: Assembly Statistics
# =========================================================
def calculate_n50(lengths):
    sorted_lengths = sorted(lengths, reverse=True)
    total = sum(sorted_lengths)
    cumulative = 0
    for l in sorted_lengths:
        cumulative += l
        if cumulative >= total / 2:
            return l
    return 0


def assembly_stats(asm_dir="data/assemblies", min_contig_len=500):
    """Parse SPAdes contigs.fasta (>=500 bp) and compute N50, L50, GC%, and total length."""
    fasta_files = sorted([f for f in os.listdir(asm_dir) if f.endswith("_contigs.fasta")])
    if not fasta_files:
        print("WARNING: No assembly FASTA files found.")
        return None

    stats = []
    for fa in fasta_files:
        sample = fa.replace("_contigs.fasta", "")
        records = [
            r for r in SeqIO.parse(os.path.join(asm_dir, fa), "fasta")
            if len(r.seq) >= min_contig_len
        ]
        lengths = [len(r.seq) for r in records]
        if not lengths:
            continue

        total = sum(lengths)
        n50 = calculate_n50(lengths)
        sorted_l = sorted(lengths, reverse=True)
        cumul, l50 = 0, 0
        for i, l in enumerate(sorted_l):
            cumul += l
            if cumul >= total / 2:
                l50 = i + 1
                break

        gc_bases = sum(str(r.seq).upper().count("G") + str(r.seq).upper().count("C") for r in records)

        stats.append({
            "sample": sample,
            "num_contigs": len(lengths),
            "total_length_bp": total,
            "genome_size_Mb": round(total / 1e6, 2),
            "N50_bp": n50,
            "L50": l50,
            "largest_contig_bp": max(lengths),
            "GC_percent": round((gc_bases / total) * 100, 2),
        })

    df = pd.DataFrame(stats)
    print("\n=== Assembly Statistics ===")
    print(df.to_string(index=False))
    df.to_csv("results/assembly_stats.tsv", sep="\t", index=False)

    poor = df[(df["N50_bp"] < 50000) | (df["num_contigs"] > 1000)]
    if not poor.empty:
        print("\nWARNING: Poor assemblies (N50 < 50 kb or >1000 contigs):")
        print(poor[["sample", "N50_bp", "num_contigs"]].to_string(index=False))
    else:
        print("\nOK: All assemblies pass baseline quality thresholds.")
    return df


# =========================================================
# SECTION 4: AMR Gene Aggregation (RGI / CARD)
# =========================================================
def aggregate_amr_results(amr_dir="results/amr"):
    """Merge RGI output tables (Perfect + Strict) and generate AMR presence/absence heatmap."""
    txt_files = sorted([f for f in os.listdir(amr_dir) if f.endswith(".txt")])
    if not txt_files:
        print("WARNING: No RGI .txt output files found.")
        return None

    all_dfs = []
    for txt in txt_files:
        sample = txt.replace(".txt", "")
        df = pd.read_csv(os.path.join(amr_dir, txt), sep="\t")
        df["sample"] = sample
        all_dfs.append(df)

    master = pd.concat(all_dfs, ignore_index=True)
    filtered = master[master["Cut_Off"].isin(["Perfect", "Strict"])].copy()
    filtered.to_csv(os.path.join(amr_dir, "all_samples_AMR_genes.tsv"), sep="\t", index=False)

    print("\n=== AMR Summary ===")
    print(f"Total Perfect + Strict hits: {len(filtered)}")
    print(f"Unique ARO terms detected:   {filtered['Best_Hit_ARO'].nunique()}")

    per_sample = (
        filtered.groupby("sample")["Best_Hit_ARO"]
        .nunique()
        .reset_index()
        .rename(columns={"Best_Hit_ARO": "unique_genes"})
        .sort_values("unique_genes", ascending=False)
    )
    print("\nUnique AMR genes per sample:")
    print(per_sample.to_string(index=False))

    pivot = filtered.pivot_table(
        index="sample",
        columns="Best_Hit_ARO",
        values="Cut_Off",
        aggfunc=lambda x: 1,
        fill_value=0,
    )

    fig, ax = plt.subplots(figsize=(max(18, len(pivot.columns) * 0.45), 7))
    sns.heatmap(
        pivot,
        cmap="YlOrRd",
        linewidths=0.3,
        linecolor="#dddddd",
        cbar_kws={"label": "Detected (1=Yes)", "shrink": 0.5},
        ax=ax,
    )
    ax.set_title("AMR Gene Presence/Absence — K. pneumoniae Clinical Isolates", fontsize=14, fontweight="bold", pad=15)
    ax.set_xlabel("AMR Gene (CARD ARO Term)", fontsize=11)
    ax.set_ylabel("Sample", fontsize=11)
    plt.xticks(rotation=55, ha="right", fontsize=7)
    plt.tight_layout()

    os.makedirs("results/figures", exist_ok=True)
    plt.savefig("results/figures/amr_heatmap.png", dpi=300, bbox_inches="tight")
    plt.savefig("results/figures/amr_heatmap.svg", bbox_inches="tight")
    plt.close()
    print("\nOK: Saved results/figures/amr_heatmap.png and .svg")
    return filtered


# =========================================================
# SECTION 5: rpoB Extraction via BLASTn
# =========================================================
def extract_rpob(
    ref_fasta="data/metadata/rpoB_reference.fasta",
    asm_dir="data/assemblies",
    out_dir="results/phylogeny",
):
    """BLAST verified K. pneumoniae rpoB reference against each assembly and extract top HSP."""
    os.makedirs(out_dir, exist_ok=True)
    fasta_files = sorted([f for f in os.listdir(asm_dir) if f.endswith("_contigs.fasta")])

    if not os.path.exists(ref_fasta):
        print(f"WARNING: Reference rpoB not found at {ref_fasta}")
        print("Fetch via: datasets download gene symbol rpoB --taxon 573 --include gene")
        return

    extracted = []
    for fa in fasta_files:
        sample = fa.replace("_contigs.fasta", "")
        contig_path = os.path.join(asm_dir, fa)
        blast_out = os.path.join(out_dir, f"{sample}_rpoB_blast.xml")

        subprocess.run(
            [
                "blastn",
                "-query", ref_fasta,
                "-subject", contig_path,
                "-outfmt", "5",
                "-out", blast_out,
                "-perc_identity", "90",
                "-qcov_hsp_perc", "80",
            ],
            check=True,
            capture_output=True,
        )

        with open(blast_out) as f:
            blast_records = list(NCBIXML.parse(f))

        if blast_records and blast_records[0].alignments:
            best_hsp = blast_records[0].alignments[0].hsps[0]
            seq = best_hsp.sbjct.replace("-", "")
            flag = " [SHORT - CHECK CONTIG BREAK]" if len(seq) < 3500 else ""
            extracted.append(f">{sample}\n{seq}")
            print(f"  OK: {sample}: rpoB extracted ({len(seq)} bp){flag}")
        else:
            print(f"  WARNING: {sample}: rpoB not found")

    out_fasta = os.path.join(out_dir, "rpoB_all_samples.fasta")
    with open(out_fasta, "w") as out:
        out.write("\n".join(extracted) + "\n")
    print(f"\nOK: Combined rpoB FASTA -> {out_fasta} ({len(extracted)} sequences)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="AMR-Watch analysis pipeline")
    parser.add_argument("--section", type=int, choices=[1, 2, 3, 4, 5], help="Run a specific section (1-5)")
    args = parser.parse_args()

    sections = {
        1: ("Validate Downloads", validate_downloads),
        2: ("Parse Trimmomatic Logs", parse_trimmomatic_logs),
        3: ("Assembly Statistics", assembly_stats),
        4: ("Aggregate AMR Results", aggregate_amr_results),
        5: ("Extract rpoB Sequences", extract_rpob),
    }

    if args.section:
        name, func = sections[args.section]
        print(f"\n{'='*50}\nRunning Section {args.section}: {name}\n{'='*50}")
        func()
    else:
        for num, (name, func) in sections.items():
            print(f"\n{'='*50}\nSection {num}: {name}\n{'='*50}")
            try:
                func()
            except Exception as e:
                print(f"  WARNING: Section {num} failed: {e}\n")
