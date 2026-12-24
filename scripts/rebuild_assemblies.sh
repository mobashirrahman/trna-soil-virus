#!/usr/bin/env bash
# Rebuild the assembled-sequence results from the pinned input panel.
# Start from a clean study checkout. No network requests.
set -euo pipefail
export LC_ALL=C PATH="$PWD/env/bin:$PATH"
d=work/reassessment
p=results/provenance
mkdir -p "$d"/{survey,more,hom,top,secondary} work/peat_trna/{cited,full}
python3 scripts/study_inputs.py --controls --metadata --check soil_logan peat_logan jgi_local lvd rfam
cp "$p/probes.faa" "$d/hom/both.faa"
awk '/^>/{keep=($1==">7site")} keep' "$p/probes.faa" >"$d/survey/probe.faa"
awk '/^>/{keep=($1==">topsoil_7X")} keep' "$p/probes.faa" >"$d/hom/top.faa"
for file in data/{carrier,peat}_logan/*.contigs.fa.zst; do
    run=$(basename "$file" .contigs.fa.zst)
    folder=work/peat_trna/cited
    if [[ "$file" == data/peat_logan/* ]]; then folder=work/peat_trna/full; fi
    # Logan in this snapshot has exactly one sequence line per record.
    zstd -dc "$file" | awk '/^>/{name=$1;next} length>=50{print name;print}' > "$folder/$run.fna.tmp"
    mv "$folder/$run.fna.tmp" "$folder/$run.fna"
done
awk '$1==">SRR34877076_70939"{print;getline;print;exit}' work/peat_trna/cited/SRR34877076.fna >"$d/survey/SRR34877076_70939.fna"
[[ $(wc -l < "$d/survey/SRR34877076_70939.fna") == 2 ]]
bash scripts/scan_bodies.sh
bash scripts/scan_sites.sh
python3 scripts/collect_contexts.py
bash scripts/retest_rf.sh
python3 scripts/summarize_bodies.py --collect
python3 scripts/read_targets.py
python3 scripts/neighborhoods.py --search

# These minimum lengths apply only to the protein search.
for file in work/peat_trna/{cited,full}/SRR*.fna data/study_logan/*.contigs.fa.zst \
    data/carrier_3300051193/Ga0528480_contigs.fna data/study_lvd/all_soil_phage.fna; do
    run=$(basename "$file" | cut -d. -f1)
    echo "Searching $run"
    f="$d/more/$run.long"
    case "$file" in
      work/peat_trna/cited/*)
        f="$d/survey/$run.fna.long"
        awk '/^>/{name=$1;next} length>=300{print name;print}' "$file" > "$f.tmp" ;;
      *.zst)
        zstd -dc "$file" | awk '/^>/{name=$1;next} length>=200{print name;print}' > "$f.tmp" ;;
      data/study_lvd/*)
        run=LVD
        f="$d/survey/$run.fna.long"
        seqkit seq -i -w 0 "$file" > "$f.tmp" ;;
      *) seqkit seq -i -w 0 -m 200 "$file" > "$f.tmp" ;;
    esac
    mv -T "$f.tmp" "$f"
    makeblastdb -dbtype nucl -in "$f" -out "$f.db" > "$f.blast.log"
    for family in top secondary; do
        probe="$d/hom/top.faa"
        if [[ "$family" == secondary ]]; then probe="$d/survey/probe.faa"; fi
        tblastn -query "$probe" -db "$f.db" -evalue 0.0001 -word_size 3 -seg yes \
           -max_target_seqs 15000 -num_threads "${THREADS:-4}" \
           -outfmt '6 sseqid pident length qstart qend sstart send evalue bitscore sframe slen' \
           > "$d/$family/$run.hits.tmp"
        mv "$d/$family/$run.hits.tmp" "$d/$family/$run.hits"
    done
done
for family in top secondary; do
    python3 scripts/collect_hits.py "$family"
    python3 scripts/select_references.py "$family"
done
# The RefSeq release URL changes over time. Only use an exact local snapshot.
if [[ -f data/study_ref/viral.1.protein.faa.gz ]]; then
    python3 scripts/study_inputs.py --check protein
    gzip -dc data/study_ref/viral.1.protein.faa.gz | makeblastdb -dbtype prot -out "$d/hom/viral" -title NCBI.viral
    cat "$d/survey/probe.faa" "$d/hom/top.faa" > "$d/hom/queries.faa"
    blastp -query "$d/hom/queries.faa" -db "$d/hom/viral" -num_threads "${THREADS:-4}" \
        -max_target_seqs 20 -evalue 0.001 \
        -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore stitle' > "$d/hom/annotation.tsv"
    diff -u <(tail -n +2 "$p/refseq_hits.tsv" | sort) <(sort "$d/hom/annotation.tsv")
fi
