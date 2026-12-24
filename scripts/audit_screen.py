#!/usr/bin/env python3
"""Audit saved assembled-sequence screen/control tables; no downloads or sequence design.

Run from any directory: python3 -I scripts/audit_screen.py
Only the standard library is required. All paths are relative to the repository.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import random

ROOT = Path(__file__).resolve().parents[1]
MOTIFS = ('GGTAA', 'CGTAA')
METRICS = ('detected', 'assessable', 'loop_exact', 'broad', 'strict', 'hairpin10')
BINS = ((0, 25), (25, 35), (35, 45), (45, 55), (55, 65), (65, float('inf')))
INPUTS = set()


def read(path):
    path = Path(path)
    INPUTS.add(path)
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(out, name, rows, fields=None):
    rows = list(rows)
    fields = fields or list(rows[0])
    with (out / name).open('w') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def flags(r):
    if not r:
        return dict.fromkeys(METRICS, 0)
    assess = r['assessable'] == '1'
    length = int(r['loop_len'] or -1)
    broad = assess and 8 <= length <= 12 and bool(r['motif_in_loop'])
    strict = broad and length == 10 and any(
        int(x.rsplit('@', 1)[1]) in (2, 3) for x in r['motif_in_loop'].split(','))
    return dict(detected=1, assessable=int(assess), loop_exact=int(assess and length == 10),
                broad=int(broad), strict=int(strict), hairpin10=int(bool(r['hairpin10'])))


def overlaps(r, s):
    a, b = sorted((int(r['sfrom']), int(r['sto'])))
    x, y = sorted((int(s['sfrom']), int(s['sto'])))
    return min(b, y) - max(a, x) + 1 > 0.5 * min(b-a+1, y-x+1)


def dedup(rows):
    """Exactly the report's stable score-greedy rule; return suppressed/retained pairs.

    This is not a transitive connected-component algorithm. Ties follow input order.
    """
    kept, seen, dropped = [], defaultdict(list), []
    for r in sorted(rows, key=lambda x: -float(x['score'])):
        key = r['contig'], r['strand']
        match = next((s for s in seen[key] if overlaps(r, s)), None)
        if match is not None:
            dropped.append((r, match))
        else:
            seen[key].append(r)
            kept.append(r)
    return kept, dropped


def summarize(rows):
    c = Counter(int(r['loop_len']) for r in rows if r['assessable'] == '1')
    return dict(loci=len(rows), assessable=sum(c.values()), loop7=c[7], loop8=c[8], loop9=c[9],
                loop10=c[10], loop11=c[11], loop12=c[12],
                motif_any=sum(bool(r['motif_any']) for r in rows),
                canonical_motif=sum(r['assessable'] == '1' and r['loop_len'] == '7'
                                    and bool(r['motif_in_loop']) for r in rows),
                broad=sum(flags(r)['broad'] for r in rows),
                strict=sum(flags(r)['strict'] for r in rows),
                hairpin10=sum(flags(r)['hairpin10'] for r in rows))


def wilson(k, n):
    if not n:
        return '', ''
    z = 1.959963984540054
    p = k / n
    mid = (p + z*z/(2*n))/(1+z*z/n)
    half = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return mid-half, mid+half


def quantile(values, q):
    v = sorted(values)
    x = (len(v)-1)*q
    lo = int(x)
    return v[lo] + (v[min(lo+1, len(v)-1)]-v[lo])*(x-lo)


def bootstrap(records, reps, seed, native_contig=False):
    """Resample original scaffold tRNAs, carrying all four variants together."""
    groups = defaultdict(list)
    for r in records:
        key = r['scaffold'].split(':')[0] if native_contig else r['scaffold']
        groups[key].append(r)
    totals = [[len(v)] + [sum(r[m] for r in v) for m in METRICS] for v in groups.values()]
    rng = random.Random(seed)
    samples = [[] for _ in METRICS]
    for _ in range(reps):
        sums = [0] * (len(METRICS)+1)
        for _ in totals:
            v = totals[rng.randrange(len(totals))]
            for i, x in enumerate(v):
                sums[i] += x
        for i in range(len(METRICS)):
            samples[i].append(sums[i+1]/sums[0])
    return {m: (quantile(v, .025), quantile(v, .975)) for m, v in zip(METRICS, samples)}


def match_truth(t, rows):
    a, b = int(t['trna_start']), int(t['trna_end'])
    matching = []
    for r in rows:
        lo, hi = sorted((int(r['sfrom']), int(r['sto'])))
        if r['strand'] == '+' and min(hi, b)-max(lo, a)+1 >= 30:
            matching.append(r)
    return max(matching, key=lambda r: float(r['score']), default=None)


def rates(records, strategy, group, reps=None, seed=72):
    n = len(records)
    ci = bootstrap(records, reps, seed) if reps else {}
    contig_ci = bootstrap(records, reps, seed, native_contig=True) if reps else {}
    result = []
    for m in METRICS:
        k = sum(r[m] for r in records)
        low, high = wilson(k, n)
        result.append(dict(strategy=strategy, group=group, metric=m, n=n, successes=k,
                           rate=k/n if n else '', wilson_low=low, wilson_high=high,
                           scaffold_bootstrap_low=ci.get(m, ('',''))[0],
                           scaffold_bootstrap_high=ci.get(m, ('',''))[1],
                           source_contig_bootstrap_low=contig_ci.get(m, ('',''))[0],
                           source_contig_bootstrap_high=contig_ci.get(m, ('',''))[1],
                           scaffolds=len({r['scaffold'] for r in records}),
                           source_contigs=len({r['scaffold'].split(':')[0] for r in records})))
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, default=ROOT/'results/screen_audit')
    ap.add_argument('--bootstrap', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=72)
    a = ap.parse_args()
    if a.bootstrap < 100:
        ap.error('--bootstrap must be at least 100')
    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    census, candidates, loci_table, loop_dist, suppressions = [], [], [], [], []
    all_loci = []
    for directory in ('full', 'cited'):
        for dpath in sorted((ROOT/'work/peat_trna'/directory).glob('*.D.loops.tsv')):
            sample = dpath.name.split('.')[0]
            wpath = dpath.with_name(sample+'.W.loops.tsv')
            d, w = read(dpath), read(wpath)
            for source, rows in (('D',d), ('W',w)):
                for r in rows:
                    r['_source'] = source
            countpath = dpath.with_name(sample+'.counts.tsv')
            INPUTS.add(countpath)
            counts = countpath.read_text().strip().split('\t')
            for strategy, rows in (('D',d), ('W',w), ('D+W',d+w)):
                loci, dropped = dedup(rows)
                reverse, _ = dedup(w+d) if strategy == 'D+W' else (loci, [])
                summary = summarize(loci)
                census.append(dict(dataset=directory, sample=sample, strategy=strategy,
                                   contigs=int(counts[3]), bp=int(counts[4]), raw_hits=len(rows),
                                   suppressed=len(dropped), **summary,
                                   reverse_order_broad=sum(flags(r)['broad'] for r in reverse),
                                   reverse_order_strict=sum(flags(r)['strict'] for r in reverse)))
                for r, keep in dropped:
                    if any(flags(r)[m] != flags(keep)[m] for m in ('assessable','broad','strict')):
                        suppressions.append(dict(sample=sample, strategy=strategy, contig=r['contig'],
                            strand=r['strand'], dropped_start=r['sfrom'], kept_start=keep['sfrom'],
                            dropped_source=r['_source'], kept_source=keep['_source'],
                            dropped_score=r['score'], kept_score=keep['score'],
                            dropped_assessable=flags(r)['assessable'], kept_assessable=flags(keep)['assessable'],
                            dropped_broad=flags(r)['broad'], kept_broad=flags(keep)['broad'],
                            dropped_strict=flags(r)['strict'], kept_strict=flags(keep)['strict']))
                if strategy != 'D+W':
                    continue
                for length, n in sorted(Counter(int(r['loop_len']) for r in loci if r['assessable']=='1').items()):
                    loop_dist.append(dict(sample=sample, loop_len=length, n=n))
                for r in loci:
                    seqhash = hashlib.sha256(r['seq'].encode()).hexdigest()
                    record = dict(dataset=directory, sample=sample, contig=r['contig'],
                                  start=min(int(r['sfrom']),int(r['sto'])),
                                  end=max(int(r['sfrom']),int(r['sto'])), strand=r['strand'],
                                  retained_source=r['_source'], score=r['score'], trunc=r['trunc'],
                                  seqlen=r['seqlen'], assessable=r['assessable'], loop_len=r['loop_len'],
                                  loop_seq=r['loop_seq'], motif_in_loop=r['motif_in_loop'],
                                  broad=flags(r)['broad'], strict=flags(r)['strict'],
                                  sequence_sha256=seqhash)
                    loci_table.append(record)
                    if flags(r)['broad']:
                        candidates.append(record)
                all_loci.extend(loci)
    write(out, 'sample_census.tsv', census)
    write(out, 'retained_loci.tsv', loci_table)
    write(out, 'candidates.tsv', candidates)
    write(out, 'loop_distribution.tsv', loop_dist)
    write(out, 'dedup_disagreements.tsv', suppressions)
    candidate_counts = []
    for directory in ('full','cited','all'):
        pool = [r for r in loci_table if directory == 'all' or r['dataset']==directory]
        for criterion in ('broad','strict'):
            selected = [r for r in pool if r[criterion]]
            candidate_counts.append(dict(dataset=directory, criterion=criterion, loci=len(selected),
                 unique_sequence_hashes=len({r['sequence_sha256'] for r in selected}),
                 accessions=len({r['sample'] for r in selected})))
    write(out, 'candidate_counts.tsv', candidate_counts)
    truth = read(ROOT/'work/peat_trna/ctrl/truth.tsv')
    assert len(truth) == len({t['ctrl'] for t in truth})
    ctrlroot = ROOT/'work/peat_trna/ctrl'
    controls = {name:read(ctrlroot/path) for name, path in (
        ('D','ctrl.full.loops.tsv'), ('W_full','ctrl.nohmm.loops.tsv'),
        ('W_window','win/ctrl.win.loops.tsv'), ('GE5K','ctrl.ge5k.loops.tsv'),
        ('MID','ctrl.mid.loops.tsv'))}
    controls['D+W_window'] = controls['D'] + controls['W_window']
    calibration, per_control, heterogeneity, comparisons = [], [], [], []
    for strategy, rows in controls.items():
        retained, _ = dedup(rows)
        raw_by, by = defaultdict(list), defaultdict(list)
        for r in rows:
            raw_by[r['contig']].append(r)
        for r in retained:
            by[r['contig']].append(r)
        records = []
        for t in truth:
            best, raw = match_truth(t, by[t['ctrl']]), match_truth(t, raw_by[t['ctrl']])
            f = flags(best)
            if t['variant'] == 'wt':
                f['loop_exact'] = int(bool(best) and best['assessable']=='1' and best['loop_len']=='7')
            rec = dict(strategy=strategy, ctrl=t['ctrl'], scaffold=t['scaffold'], variant=t['variant'],
                       wt_score=float(t['wt_score']), **f,
                       raw_broad=flags(raw)['broad'], raw_strict=flags(raw)['strict'],
                       hit_score=best['score'] if best else '',
                       measured_loop=best['loop_len'] if best else '')
            records.append(rec)
        per_control.extend(records)
        for group in ('wt','engineered'):
            subset = [r for r in records if (r['variant']=='wt') == (group=='wt')]
            calibration.extend(rates(subset, strategy, group, a.bootstrap, a.seed))
        for variant in ('A_GG','B_GG','A_CG','B_CG'):
            calibration.extend(rates([r for r in records if r['variant']==variant], strategy, variant))
        eng = [r for r in records if r['variant']!='wt']
        for lo,hi in BINS:
            calibration.extend(rates([r for r in eng if lo <= r['wt_score'] < hi], strategy,
                                     f'engineered_score_{lo}_{hi}'))
        for accession in sorted({r['scaffold'].split('_')[0] for r in eng}):
            calibration.extend(rates([r for r in eng if r['scaffold'].split('_')[0]==accession],
                                     strategy, f'engineered_source_{accession}'))
        grouped = defaultdict(list)
        for r in eng:
            grouped[r['scaffold']].append(r)
        for metric in ('broad','strict'):
            hist = Counter(sum(r[metric] for r in group) for group in grouped.values())
            for successes,n in sorted(hist.items()):
                heterogeneity.append(dict(strategy=strategy, metric=metric,
                                          successes_of_four=successes, scaffolds=n))
        comparisons.append(dict(strategy=strategy, controls=len(records),
            broad_changed_by_dedup=sum(r['broad']!=r['raw_broad'] for r in records),
            strict_changed_by_dedup=sum(r['strict']!=r['raw_strict'] for r in records)))
    write(out, 'control_outcomes.tsv', per_control)
    write(out, 'calibration.tsv', calibration)
    write(out, 'scaffold_heterogeneity.tsv', heterogeneity)
    write(out, 'control_dedup_effect.tsv', comparisons)
    # Compare identical target controls across full and windowed W, using final flags.
    indexed = {(r['strategy'],r['ctrl']):r for r in per_control}
    parity = []
    for metric in METRICS:
        for group in ('wt','engineered'):
            selected = [t for t in truth if (t['variant']=='wt')==(group=='wt')]
            disagreements = [t['ctrl'] for t in selected
                if indexed['W_full',t['ctrl']][metric] != indexed['W_window',t['ctrl']][metric]]
            parity.append(dict(group=group, metric=metric, n=len(selected),
                               disagreements=len(disagreements), control_ids=','.join(disagreements)))
    write(out, 'window_full_parity.tsv', parity)
    INPUTS.update(ROOT/p for p in ('scripts/trna_screen_report.py','scripts/score_loop_ctrl.py',
        'scripts/ac_loop.py','scripts/lift_tbl.py','scripts/motif_windows.py',
        'scripts/make_loop_ctrl.py','scripts/audit_screen.py','work/peat_trna/run_full.sh',
        'work/peat_trna/run_cited.sh'))
    option_rows=[]
    for path in sorted(ctrlroot.rglob('*.tbl')):
        INPUTS.add(path)
        lines=path.read_text().splitlines()
        for line in lines:
            if line.startswith(('# Version:', '# Option settings:')):
                option_rows.append(dict(path=str(path.relative_to(ROOT)), metadata=line))
    write(out,'saved_control_commands.tsv',option_rows)
    manifest=[]
    for path in sorted(INPUTS):
        manifest.append(dict(path=str(path.relative_to(ROOT)), bytes=path.stat().st_size,
                             sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    write(out,'input_manifest.tsv',manifest)
    totals = dict(bootstrap_replicates=a.bootstrap, seed=a.seed, samples=len(census)//3,
                  raw_hits=sum(r['raw_hits'] for r in census if r['strategy']=='D+W'),
                  **summarize(all_loci), candidate_counts=candidate_counts)
    (out/'summary.json').write_text(json.dumps(totals,indent=2)+'\n')
    print(json.dumps(totals,indent=2))


if __name__ == '__main__':
    main()
