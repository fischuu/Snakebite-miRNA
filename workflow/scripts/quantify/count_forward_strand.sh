#!/usr/bin/env bash
# Count reads per miRBase entry in a STAR alignment against a mature/hairpin
# FASTA, using forward-strand alignments only.
#
# Usage: count_forward_strand.sh <in.bam> <out.txt> <sort_tmp_dir>
#
# miRBase entries are single-stranded RNA and small-RNA library preps are
# strand-specific (reads are sense), so a reverse-strand (0x10) alignment to a
# mature/hairpin entry is never a real hit. STAR still aligns to both strands
# and picks the primary at random among equally good hits
# (--outMultimapperOrder Random), so a read matching one entry and the reverse
# complement of another (e.g. bta-let-7b-5p / bta-miR-3596-3p) lands on the
# antisense entry about half the time. Dropping reverse primaries alone
# (samtools view -F 272) would lose those reads rather than reassign them,
# because their forward hit is only a secondary alignment. Per read, this
# counts instead:
#   - the primary alignment if it is on the forward strand (STAR's own random
#     pick among the best hits);
#   - otherwise the best-scoring (AS) forward secondary alignment, ties broken
#     at random with a fixed seed so reruns give identical counts;
#   - nothing, if the read only has reverse-strand alignments;
#   - "*", if the read is unmapped (--outSAMunmapped Within: flag 0x4 only,
#     RNAME "*"), as before.
# Output keeps the `uniq -c` format ("<count> <reference>"); a one-line
# summary goes to stderr.
set -euo pipefail

bam=$1
out=$2
sort_tmp=$3

# -F 2064: drop reverse-strand (0x10) and supplementary (0x800) records, keep
# primary, secondary and unmapped ones; reduce each to name, P/S, reference, AS.
samtools view -F 2064 "$bam" \
    | awk -v OFS='\t' '{
        as = 0
        for (i = 12; i <= NF; i++) if (substr($i, 1, 5) == "AS:i:") { as = substr($i, 6) + 0; break }
        print $1, (int($2 / 256) % 2 ? "S" : "P"), $3, as
      }' \
    | LC_ALL=C sort -T "$sort_tmp" -k1,1 \
    | awk 'BEGIN { srand(1) }
        $1 != read { if (read != "") print ref; read = $1; n = 0; done = 0 }
        done { next }
        $2 == "P" { ref = $3; done = 1; next }
        n == 0 || $4 > best { best = $4; ref = $3; n = 1; next }
        $4 == best { n++; if (rand() * n < 1) ref = $3 }
        END { if (read != "") print ref }' \
    | LC_ALL=C sort -T "$sort_tmp" \
    | uniq -c > "$out"

mapped=$(samtools view -c -F 2308 "$bam")
read -r counted unmapped < <(awk '$2 == "*" { u += $1; next } { c += $1 } END { print c + 0, u + 0 }' "$out")
echo "$(basename "$bam"): $mapped mapped reads, $counted counted on the forward strand," \
     "$((mapped - counted)) with reverse-strand hits only (not counted), $unmapped unmapped" >&2
