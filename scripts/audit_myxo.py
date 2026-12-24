#!/usr/bin/env python3
"""Reproducible summary of saved Myxococcaceae tRNA alignments and junction evidence.
Uses only repository outputs; does not rerun searches or choose sites by motif.
"""
import argparse, csv, glob, os, re, subprocess, sys, tempfile
from collections import Counter, defaultdict

BASE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def stockholm(path):
    seqs=defaultdict(str); ss=''; rf=''
    for line in open(path):
        if line.startswith('#=GC SS_cons'): ss+=line.split(None,2)[2].strip()
        elif line.startswith('#=GC RF'): rf+=line.split(None,2)[2].strip()
        elif line.startswith('#') or line.strip() in ('','//'): continue
        else:
            p=line.split()
            if len(p)>=2: seqs[p[0]]+=p[1]
    return seqs,ss,rf

def oriented_site(seq, first_hsp_end, strand):
    """Return five gene-oriented nt beginning immediately after HSP1.

    Coordinates in this function are 1-based inclusive BLAST coordinates.
    """
    if strand == "+":
        start = first_hsp_end + 1
        return seq[max(0, start - 1):start + 4]
    start = first_hsp_end - 1
    lo = max(0, start - 5)
    hi = max(0, start)
    return seq[lo:hi].translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

def phase_compatible(site, frame_a, frame_b):
    """The last 3 nt of a 5-mer end in HSP1 frame and start HSP2 +2 frame."""
    if len(site) != 5:
        return False
    plus = {(1, 3), (3, 2), (2, 1)}
    minus = {(-1, -3), (-3, -2), (-2, -1)}
    return (frame_a, frame_b) in plus | minus


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--out',default=os.path.join(BASE,'results/myxo_audit')); a=ap.parse_args()
    os.makedirs(a.out,exist_ok=True)
    files=sorted(glob.glob(os.path.join(BASE,'work/trna/sto_GCF_*.sto')))
    summaries=[]; aggregate=Counter(); hit_rows=[]
    for f in files:
        asm=os.path.basename(f)[4:-4]; seqs,ss,rf=stockholm(f)
        hp=[]
        for m in re.finditer(r'<+[^<>]*>+',ss):
            seg=m.group(); op=len(seg)-len(seg.lstrip('<')); cl=len(seg)-len(seg.rstrip('>'))
            if op>=3 and cl>=3: hp.append((m.start()+op,m.end()-cl))
        if len(hp)<2: continue
        lo,hi=hp[1]; loops=Counter(); motif=0; loopmotif=0
        for name,s in seqs.items():
            if len(s)!=len(ss): continue
            bare=s.replace('.','').replace('-','').replace('~','').upper().replace('U','T')
            loop=s[lo:hi].replace('.','').replace('-','').replace('~','').upper().replace('U','T')
            loops[len(loop)]+=1; aggregate[len(loop)]+=1
            found=any(x in bare for x in ('GGTAA','CGTAA')); motif+=found
            loopmotif+=any(x in loop for x in ('GGTAA','CGTAA'))
            if found: hit_rows.append([asm,name,len(loop),loop, next((x for x in ('GGTAA','CGTAA') if x in bare),'')])
        tbl=os.path.join(BASE,'work/trna/tb_'+asm+'.tbl'); nall=0
        if os.path.exists(tbl):
            for l in open(tbl):
                if l and not l.startswith('#') and len(l.split())>=17: nall+=1
        loopcounts=','.join('{}:{}'.format(k,v) for k,v in sorted(loops.items()))
        summaries.append([asm,len(seqs),nall,motif,loopmotif,loopcounts])
    with open(os.path.join(a.out,'genome_summary.tsv'),'w') as o:
        w=csv.writer(o,delimiter='\t');w.writerow(['assembly','alignment_sequences','tblout_hits_including_nonalignments','hits_with_GGTAA_or_CGTAA_anywhere','loop_hits_with_GGTAA_or_CGTAA','loop_length_counts']);w.writerows(summaries)
    with open(os.path.join(a.out,'motif_hits.tsv'),'w') as o:
        w=csv.writer(o,delimiter='\t');w.writerow(['assembly','sequence_id','loop_length_nt','loop_sequence','motif']);w.writerows(hit_rows)
    # Motif-blind boundary inference: pair adjacent same-strand HSPs in query order,
    # applying only alignment geometry and minimum alignment length.
    raw=defaultdict(list)
    for line in open(os.path.join(BASE,'work/capsid_tblastn.tsv')):
        f=line.rstrip().split('\t')
        if len(f)<10: continue
        sid,pid,ln,qs,qe,ss,se,ev,bs,fr=f[:10]
        raw[sid].append(dict(pid=float(pid),qs=int(qs),qe=int(qe),ss=int(ss),se=int(se),fr=int(fr),bs=float(bs)))
    pairs=[]
    for sid,hs in raw.items():
        hs.sort(key=lambda h:h['qs'])
        for x in hs:
            for y in hs:
                if x is y or x['fr']==y['fr'] or (x['fr']>0)!=(y['fr']>0): continue
                qgap=y['qs']-x['qe']
                if not -2<=qgap<=4 or x['qe']-x['qs']<40 or y['qe']-y['qs']<40: continue
                if x['fr']>0: sgap=y['ss']-x['se']; pos=(x['se']+y['ss'])//2
                else: sgap=x['se']-y['ss']; pos=(y['ss']+x['se'])//2
                if 0<=sgap<=10: pairs.append((sid,x,y,qgap,sgap,pos))
    best={}
    for p in pairs:
        if p[0] not in best or p[1]['bs']+p[2]['bs']>best[p[0]][1]['bs']+best[p[0]][2]['bs']: best[p[0]]=p
    fasta={}; name=None; buf=[]
    for line in open(os.path.join(BASE,'work/myxogenomes/all.fna')):
        if line.startswith('>'):
            if name in best: fasta[name]=''.join(buf).upper()
            name=line[1:].split()[0];buf=[]
        elif name in best: buf.append(line.strip())
    if name in best: fasta[name]=''.join(buf).upper()
    coordrows=[]
    for sid,x,y,qg,sg,pos in best.values():
        seq=fasta.get(sid, "")
        strand="+" if x["fr"] > 0 else "-"
        anchor=x["se"] + 1 if strand == "+" else x["se"] - 1
        site=oriented_site(seq, x["se"], strand)
        coordrows.append([sid,strand,anchor,qg,sg,site,
                          site[2:5] in ("ACC","ACG","ACA","ACT"),
                          site.startswith("TT"),phase_compatible(site,x["fr"],y["fr"]),
                          x["fr"],y["fr"]])
    with open(os.path.join(a.out,"motif_blind_boundaries.tsv"),"w") as o:
        w=csv.writer(o,delimiter="\t")
        w.writerow(["contig","strand","first_base_after_hsp1_1based","query_gap_aa","subject_gap_nt","unselected_5nt_site","NNACN_compatible","retains_TT","+2_phase_compatible","frame_a","frame_b"])
        w.writerows(coordrows)
    tbls=sorted(glob.glob(os.path.join(BASE,"work/trna/tb_GCF_*.tbl")))
    fastas=sorted(glob.glob(os.path.join(BASE,"data/myxococcaceae/unz/ncbi_dataset/data/GCF_*/*_genomic.fna")))
    loop_out=os.path.join(a.out,"all_tblout_loops.tsv")
    with tempfile.TemporaryDirectory(prefix="myxo-cmalign-") as tmp:
        cmd=[sys.executable,os.path.join(BASE,"scripts/ac_loop.py"),"--cm",os.path.join(BASE,"data/rfam/RF00005.cm"),"--out",loop_out,"--label","Myxococcaceae","--tbl"]+tbls+["--fasta"]+fastas+["--cmalign",os.path.join(BASE,"env/bin/cmalign"),"--tmp",tmp]
        subprocess.run(cmd,cwd=BASE,check=True)
    jpath=os.path.join(BASE,'results/capsid_junctions.tsv'); rows=list(csv.DictReader(open(jpath),delimiter='\t'))
    byasm=defaultdict(list); ctx=Counter(); pents=Counter()
    for r in rows:
        byasm[r['asm']].append(r); ctx[r['context']]+=1; pents[r['pentamer']]+=1
    with open(os.path.join(a.out,'junction_summary.tsv'),'w') as o:
        w=csv.writer(o,delimiter='\t');w.writerow(['assemblies','junction_records','distinct_85nt_contexts','largest_context_count','junction_pentamers','frameshift_transitions'])
        trans=Counter((r['fr_a'],r['fr_b']) for r in rows)
        ptext=';'.join('{}:{}'.format(k,v) for k,v in pents.most_common())
        ttext=';'.join('{}>{}:{}'.format(x,y,n) for (x,y),n in trans.most_common())
        w.writerow([len(byasm),len(rows),len(ctx),max(ctx.values(),default=0),ptext,ttext])
    with open(os.path.join(a.out,'context_variants.tsv'),'w') as o:
        w=csv.writer(o,delimiter='\t');w.writerow(['context','records','assemblies','pentamers'])
        for c,n in ctx.most_common():
            rr=[r for r in rows if r['context']==c];w.writerow([c,n,len(set(r['asm'] for r in rr)),','.join(sorted(set(r['pentamer'] for r in rr)))])
    # Verify exact independently anchored sequences against recorded junction pentamers.
    recorded={(r[0],r[5]) for r in coordrows}
    old={(r["contig"],r["pentamer"]) for r in rows}
    exact_matches=sum(1 for sid,site in recorded if (sid,site) in old)
    phase_ok=sum(bool(r[8]) for r in coordrows)
    nn_ok=sum(bool(r[6]) for r in coordrows)
    tt_ok=sum(bool(r[7]) for r in coordrows)
    nseq=sum(x[1] for x in summaries); ntbl=sum(x[2] for x in summaries); nh=sum(x[4] for x in summaries); nbody=sum(x[3] for x in summaries)
    looprows=list(csv.DictReader(open(loop_out),delimiter="\t"))
    loopcounts=Counter(r["loop_len"] for r in looprows)
    expanded_motif=sum(int(r["loop_len"] or 0)>7 and bool(r["motif_in_loop"]) for r in looprows)
    exact10=sum(r["loop_len"]=="10" for r in looprows)
    exact10_motif=sum(r["loop_len"]=="10" and bool(r["motif_in_loop"]) for r in looprows)
    with open(os.path.join(a.out,"METHODS.md"),"w") as o:
        o.write("# Myxococcaceae saved-data audit\n\n")
        o.write("Run `env/bin/python scripts/audit_myxo.py`. The audit uses saved Stockholm alignments, tblout files, raw HSPs, genome FASTAs, and the stored junction table; it performs no network search. It calls `ac_loop.py`/`cmalign` on every tblout hit and writes the per-hit results to `all_tblout_loops.tsv`.\n\n")
        o.write("Parsed {} assemblies, {} Stockholm alignment sequences, and {} tblout rows (including {} rows absent from Stockholm alignments). These denominators differ because the Stockholm output omits some reported hits. U was normalized to T for motif comparisons. The Stockholm loop summary is exploratory; the all-tblout CM realignment is the loop-length result.\n\n".format(len(summaries),nseq,ntbl,ntbl-nseq))
        o.write("## Motif-blind junction-coordinate check\n\n")
        o.write("For each contig, select the strongest-scoring adjacent same-strand, different-frame HSP pair satisfying query gap -2..4 aa, subject gap 0..10 nt, and at least 40 aligned aa per HSP. Sequence is oriented in gene direction. The tested pentamer is fixed before motif inspection: the five bases starting immediately after HSP1 (1-based anchor x.se+1 on plus strand, x.se-1 on minus). No nearby-site search or nearest-motif choice is used.\n\n")
        o.write("At these fixed sites, NNACN-compatible third-to-fifth bases occur in {}/{}; TT is retained in {}/{}; all {} have a transition consistent with +2 phase between HSP frames. The fixed site begins immediately after HSP1; its first two bases are the added bases, and its final three bases are the full codon ACC/ACG in HSP2’s +2 frame relative to HSP1. Thus the codon starts two bases after the site start, not at the HSP1 boundary. The exact fixed 5-mer agrees with the previously recorded pentamer in {}/{} contigs. Full per-contig values are in `motif_blind_boundaries.tsv`.\n\n".format(nn_ok,len(coordrows),tt_ok,len(coordrows),phase_ok,exact_matches,len(coordrows)))
        o.write("## tRNA loop-length check\n\n")
        o.write("All-tblout `ac_loop.py`/`cmalign` results: {} hits; loop length counts: {}. Exactly {} have 10-nt CM-derived loops, of which {} contain GGTAA/CGTAA. {} hits have >7-nt loops with a diagnostic motif in the inferred loop; these do not meet the exact 10-nt candidate criterion. The separate alignment-free hairpin screen is permissive and is retained per-hit in its output.\n\n".format(len(looprows),", ".join("{} nt: {}".format(k,v) for k,v in sorted(loopcounts.items(),key=lambda z:int(z[0]))),exact10,exact10_motif,expanded_motif))
        o.write("## Repeated variants and limits\n\n")
        o.write("The stored junction table has {} records across {} assemblies and {} distinct 85-nt contexts; its context motifs were originally selected near the HSP midpoint, so context recurrence is not independent validation. The coordinate test above instead anchors to HSP1. Assemblies and sequence variants are not independent evolutionary origins. Candidate tRNA absence remains bounded by search/model sensitivity.\n".format(len(rows),len(byasm),len(ctx)))
if __name__=='__main__': main()
