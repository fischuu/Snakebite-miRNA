#!/usr/bin/env bash
# Put the sequence of each FASTA record into one line and, if a species is given, keep only its records.
#
# Usage: linearise_fasta.sh [species] < in.fa > out.fa
#
# miRBase wraps the sequences of hairpin.fa, so a hairpin takes several lines. Anything that takes
# the header and the one line after it (grep -A 1) loses the rest, which is often the 3' arm. A record is
# of a species if its name, the header up to the first space, starts with "<species>-". So a species
# code somewhere else in a header doesn't count. Stops if the species has no record.
awk -v species="${1:-}" '
function flush() {
    if (kept) print header "\n" sequence
}
/^>/ {
    flush()
    header = $0
    sequence = ""
    kept = (species == "" || index(substr($1, 2), species "-") == 1)
    found += kept
    next
}
{ gsub(/[ \t\r]/, ""); sequence = sequence $0 }
END {
    flush()
    if (!found) {
        print "ERROR: no record" (species == "" ? "" : " of the species " species) " in this FASTA file" > "/dev/stderr"
        exit 1
    }
}
'
