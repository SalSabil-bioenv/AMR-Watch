#!/usr/bin/env bash
set -euo pipefail

THREADS=4
ASM="data/assemblies"
AMR_OUT="results/amr"
TMPDIR="/mnt/d/AMR-Watch/.tmp"

export TMPDIR
mkdir -p "$AMR_OUT" "$TMPDIR"

if [[ ! -d "localDB" ]]; then
    echo "ERROR: ./localDB not found in $(pwd). Run 'rgi load --card_json db/card/card.json --local' from /mnt/d/AMR-Watch first." >&2
    exit 1
fi

tail -n +2 data/metadata/sample_list.tsv | cut -f1 | tr -d '\r' | while read -r acc; do
    [[ -z "$acc" ]] && continue
    FASTA="$ASM/${acc}_contigs.fasta"

    if [[ ! -s "$FASTA" ]]; then
        echo "ERROR: Missing assembly $FASTA" >&2
        exit 1
    fi

    if [[ -s "$AMR_OUT/${acc}.txt" ]]; then
        echo "SKIP: $acc already annotated by RGI"
        continue
    fi

    echo "--- [$(date +%H:%M:%S)] Running RGI (DIAMOND) on $acc ---"
    rgi main \
        --input_sequence "$FASTA" \
        --output_file "$AMR_OUT/$acc" \
        --input_type contig \
        --alignment_tool DIAMOND \
        --clean \
        --local \
        -n "$THREADS"

    echo "OK: $acc -> $AMR_OUT/${acc}.txt"
done

echo "=== All RGI annotations complete ==="
ls -lh "$AMR_OUT"/*.txt