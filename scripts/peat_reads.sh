#!/usr/bin/env bash
# Separate peat panel, ephemeral SRA archives. Requires SRA Toolkit,
# curl, sha256sum, g++ and the repository's scripts/body_scan.cpp.
set -euo pipefail
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment/peat
mkdir -p "$d"
if [[ $# == 0 ]];then
    g++ -O3 -std=c++17 -Wall -Wextra -pedantic scripts/body_scan.cpp -o "$d/scan"
    printf "%s\n" SRR35912867 SRR8676597 SRR8839596 SRR8839730 SRR8694729 SRR8839588 SRR8693972 |xargs -P "${JOBS:-1}" -n1 bash "$0"
    exit 0
fi
r=$1
case "$r" in SRR35912867|SRR8676597|SRR8839596|SRR8839730|SRR8694729|SRR8839588|SRR8693972) ;; *) exit 2;; esac
if test -s "$d/$r.done";then exit 0;fi
temp="$(mktemp -d "${TMPDIR:-/tmp}/study72.peat.XXXXXXXX")"
trap 'rm -f -- "$temp/$r.sra"; rmdir "$temp"' EXIT
curl -fsSL --retry 4 --connect-timeout 20 --max-time 7200 "https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r" -o "$temp/$r.sra" -w "$r, %{size_download} bytes, %{speed_download}/s\n"
sha256sum "$temp/$r.sra" | awk -v run=$r '{print $1"  data/study_reads/"run".sra"}' > "$d/$r.sha256"
grep -Fx -f "$d/$r.sha256" results/provenance/input_digests.sha256 >/dev/null || {
    echo "$r archive checksum differs from the recorded version." >&2; exit 1;
}
vdb-dump "$temp/$r.sra" -f tab -C READ,READ_LEN | "$d/scan" --reads > "$d/$r.tsv.tmp" 2> "$d/$r.stats"
mv "$d/$r.tsv.tmp" "$d/$r.tsv"
tail -1 "$d/$r.stats" | tee "$d/$r.done"
