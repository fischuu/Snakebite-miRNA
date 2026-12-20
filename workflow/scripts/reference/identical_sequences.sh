#!/usr/bin/env bash
# List miRBase entries whose sequences are identical to another entry in the
# same FASTA (e.g. bta-miR-124a-3p / bta-miR-124b-3p). An aligner cannot tell
# such entries apart, on either strand, so STAR/Bowtie split their reads
# between them at random; sum their counts under merged_feature instead.
# Reads a FASTA on stdin, writes a TSV to stdout (header: feature,
# merged_feature, sequence), one row per entry that has at least one
# identical twin, in FASTA order. merged_feature joins all members with "/".
awk '
/^>/ {
    name = substr($1, 2)
    order[++n] = name
    next
}
{ seq[name] = seq[name] toupper($0) }
END {
    for (i = 1; i <= n; i++) {
        s = seq[order[i]]
        # Not "s in members": some awks make members[s] before they look at the right side
        members[s] = size[s] ? members[s] "/" order[i] : order[i]
        size[s]++
    }
    print "feature\tmerged_feature\tsequence"
    for (i = 1; i <= n; i++) {
        s = seq[order[i]]
        if (size[s] > 1) print order[i] "\t" members[s] "\t" s
    }
}
'
