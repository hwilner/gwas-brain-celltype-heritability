#!/usr/bin/env bash
# Verify deterministic regeneration of the committed Paper 1 figure package.
#
# This script is data-free: it reads only the committed reports/ tables and
# compares two independent figure builds byte-for-byte. It also checks that
# every committed manuscript SVG regenerates identically. The external-data
# clean-room re-run remains separate (issue #8).

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "usage: $0 <temporary-output-parent>" >&2
    exit 2
fi

out_parent="$1"
first="$out_parent/figures-first"
second="$out_parent/figures-second"

rm -rf "$first" "$second"
mkdir -p "$out_parent"

python -m celltype_heritability.figures \
    --reports-dir reports \
    --out-dir "$first"
python -m celltype_heritability.figures \
    --reports-dir reports \
    --out-dir "$second"

find "$first" -type f | grep -q .
diff -r "$first" "$second"

for figure in figures/*.svg; do
    name="$(basename "$figure")"
    echo "checking $name"
    cmp "$figure" "$first/$name"
done
