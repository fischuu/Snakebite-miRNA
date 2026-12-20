#!/usr/bin/env bash
# Do the scripts for miRBase count and filter right? Takes a second, and needs samtools and awk:
#
#     bash tests/mirbase/run_test.sh
#
# Without samtools, take a container that has it, for example:
#
#     docker run --rm -v "$PWD":/w -w /w <image with samtools> bash tests/mirbase/run_test.sh
#
# All expected results are worked out by hand.
set -euo pipefail

scripts=$(cd "$(dirname "$0")/../../workflow/scripts" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
failed=0

same() {  # what, expected, found
    if [ "$2" = "$3" ]; then echo "ok      $1"; else echo "WRONG   $1"; echo "  expected: $2"; echo "  found:    $3"; failed=1; fi
}

# ---- Reads on miRBase, forward strand only --------------------------------------------------------------------------
# let-7b and its reverse complement miR-3596 share their reads. Flags: 0 forward, 16 reverse, 256 another place, 4 unmapped
{
    printf '@SQ\tSN:let-7b\tLN:22\n@SQ\tSN:miR-3596\tLN:22\n@SQ\tSN:miR-9\tLN:22\n'
    while read -r name flag entry score; do
        if [ "$flag" = 4 ]; then printf '%s\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t*\n' "$name"
        else printf '%s\t%s\t%s\t1\t255\t10M\t*\t0\t0\tACGTACGTAC\t*\tNH:i:1\tAS:i:%s\n' "$name" "$flag" "$entry" "$score"; fi
    done <<'READS'
forward 0 let-7b 21
reverse_first 16 miR-3596 21
reverse_first 256 let-7b 21
best_of_two 16 miR-3596 21
best_of_two 256 miR-9 9
best_of_two 256 let-7b 20
reverse_only 16 miR-3596 21
nowhere 4
READS
} | samtools view -b -o in.bam -

bash "$scripts/quantify/count_forward_strand.sh" in.bam counts.txt "$tmp" 2> log
same "reads of let-7b aren't shared with its reverse complement" "1 *;3 let-7b;" "$(awk '{ printf "%s %s;", $1, $2 }' counts.txt)"
same "what the log says" "in.bam: 4 mapped reads, 3 counted on the forward strand, 1 with reverse-strand hits only (not counted), 1 unmapped" "$(cat log)"

# ---- miRBase itself --------------------------------------------------------------------------------------------------
# The first hairpin takes two lines, the second names cow without being of cow, and the last has its sequence twice
cat > hairpin.fa <<'FASTA'
>bta-mir-141 MI1 Bos taurus miR-141 stem-loop
GGCCTGGCTGGGTCCATCTTCCAGTACAGTGTTGGATGGTCTAATTGTGAAGCTCCTAACACTGTCTGGT
AAAGATGGCCCCCGGGTTCA
>hsa-mir-9 like bta-mir-9
ACGT
>bta-mir-9 MI2
ACGT
>xbta-mir-1 MI3
GGGG
>bta-mir-9b MI4
AC
GT
FASTA
bash "$scripts/reference/linearise_fasta.sh" bta < hairpin.fa > cow.fa
same "the hairpins of one species" ">bta-mir-141 >bta-mir-9 >bta-mir-9b" "$(awk '/^>/ { printf "%s%s", s, $1; s = " " }' cow.fa)"
same "each has one line, with the 3' arm of miR-141" "6 1" "$(grep -c '' cow.fa) $(grep -c TAACACTGTCTGGTAAAGATGG cow.fa)"
same "without a species, all of them" "5" "$(bash "$scripts/reference/linearise_fasta.sh" < hairpin.fa | grep -c '>')"
same "a species that miRBase doesn't have" "stopped" "$(bash "$scripts/reference/linearise_fasta.sh" xyz < hairpin.fa 2> /dev/null || echo stopped)"
same "entries with the same sequence" "bta-mir-9 bta-mir-9/bta-mir-9b;bta-mir-9b bta-mir-9/bta-mir-9b;" \
    "$(bash "$scripts/reference/identical_sequences.sh" < cow.fa | awk 'NR > 1 { printf "%s %s;", $1, $2 }')"

exit $failed
