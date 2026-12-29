#!/usr/bin/env bash
# Turn a FinaleDB fragment file into the pipeline's uniform format.
#   fetch_fragments.sh region <url>  <contigs> <chrom.sizes> <out.bgz> <stats.tsv> <threads>
#   fetch_fragments.sh whole  <file> <contigs> <chrom.sizes> <out.bgz> <stats.tsv> <threads>
# "region" reads only the wanted chromosomes over HTTPS, using the remote tabix
# index. "whole" reads a file that has already been downloaded.
set -euo pipefail
mode="$1" source="$2" contigs="$3" sizes="$4" out="$5" stats="$6" threads="$7"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

stream() {
    if [[ "$mode" == whole ]]; then
        bgzip -dc -@ "$threads" "$source"
        return
    fi
    # The source may call a chromosome 22 or chr22.
    local names wanted=() c
    names="$(tabix -D -l "$source")"
    for c in ${contigs//,/ }; do
        if grep -qx "$c" <<<"$names"; then wanted+=("$c")
        elif grep -qx "${c#chr}" <<<"$names"; then wanted+=("${c#chr}")
        else echo "ERROR: $c is not in the index of $source" >&2; return 1
        fi
    done
    tabix -D "$source" "${wanted[@]}"
}

stream |
    LC_ALL=C awk -v contigs="$contigs" -v sizes="$sizes" -v stats="$stats" -f "$here/standardise.awk" |
    bgzip -@ "$threads" -c > "$out"
tabix -f -0 -s 1 -b 2 -e 3 "$out"
