#!/usr/bin/env bash
set -euo pipefail

THREADS=4
PHYLO="results/phylogeny"
SEQS="$PHYLO/rpoB_all_samples.fasta"
ALN="$PHYLO/rpoB_aligned.fasta"

if [[ ! -s "$SEQS" ]]; then
    echo "ERROR: $SEQS not found. Run 'python scripts/07_biopython_parse.py --section 5' first." >&2
    exit 1
fi

echo "=== [1/3] Multiple Sequence Alignment (MAFFT --auto) ==="
mafft --auto --thread "$THREADS" "$SEQS" > "$ALN"
echo "OK: Alignment saved -> $ALN"

echo "=== [2/3] Alignment Diagnostics (Variable / Parsimony-Informative Sites) ==="
python - << 'EOF'
from Bio import AlignIO
aln = AlignIO.read("results/phylogeny/rpoB_aligned.fasta", "fasta")
n_seq, length = len(aln), aln.get_alignment_length()
var_sites = 0
pi_sites = 0
for i in range(length):
    col = [c for c in aln[:, i].upper() if c in "ACGT"]
    counts = {b: col.count(b) for b in set(col)}
    if len(counts) > 1:
        var_sites += 1
        if sum(v >= 2 for v in counts.values()) >= 2:
            pi_sites += 1
print(f"Sequences: {n_seq} | Aligned length: {length} bp | Variable sites: {var_sites} | Parsimony-informative: {pi_sites}")
EOF

echo "=== [3/3] Maximum-Likelihood Phylogeny (RAxML GTR+Gamma, 1000 rapid bootstraps) ==="
cd "$PHYLO"
rm -f RAxML_*.AMR_WATCH rpoB_aligned.fasta.reduced

raxmlHPC-PTHREADS \
    -f a \
    -m GTRGAMMA \
    -p 12345 \
    -x 12345 \
    -N 1000 \
    -s rpoB_aligned.fasta \
    -n AMR_WATCH \
    -T "$THREADS"

echo "OK: Best ML tree with bootstrap support -> $PHYLO/RAxML_bipartitions.AMR_WATCH"
ls -lh RAxML_*.AMR_WATCH