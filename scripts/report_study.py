#!/usr/bin/env python3
"""Build a seven-page vector research brief and a stand-alone data figure.
Run from the repository root with ReportLab and Lato/DejaVu installed."""
import csv,os
from collections import Counter
from pathlib import Path
from xml.sax.saxutils import escape
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from study_common import OUT,PRIMARY,rows

DIR=Path('report')
DIR.mkdir(exist_ok=True)
ROOT=Path('results')
fonts=Path(os.environ.get('STUDY_FONTS','/usr/share/fonts/truetype'))
for key,name in [('R','lato/Lato-Regular.ttf'),('B','lato/Lato-Bold.ttf'),
              ('H','lato/Lato-Heavy.ttf'),('M','dejavu/DejaVuSansMono.ttf'),
              ('MB','dejavu/DejaVuSansMono-Bold.ttf')]:
    fm.registerFont(TTFont(key,str(fonts/name)))
INK='#112F40'; BODY='#273E4B'; MUT='#47606C'; TEAL='#006C63'; LIGHT='#E1F2EE'
AMBER='#984418'; GOLD='#FDEBDD'; LINE='#CCD9DE';BG='#F2F6F7'; WHITE='#FFFFFF'; BLUE='#245980'
W,H=600,848
X=42;RW=W-2*X
os.environ.setdefault('SOURCE_DATE_EPOCH','1797811200')
C=canvas.Canvas(str(DIR/'soil-virus-study.pdf'),pagesize=(W,H),pageCompression=1,invariant=1)
C.setTitle('Seven interruptions in a soil-virus capsid marker')
C.setAuthor('Independent computational reassessment')
C.setSubject('DNA evidence, comparative reading frames and remaining mechanistic uncertainty')
def width(s,f,z):return fm.stringWidth(s,f,z)
def box(x,y,w,h,fill=BG,r=0):
    C.setFillColor(HexColor(fill));C.roundRect(x,H-y-h,w,h,r,fill=1,stroke=0)
def line(x,y,x1,y1,color=LINE,wt=.7):
    C.setStrokeColor(HexColor(color));C.setLineWidth(wt);C.line(x,H-y,x1,H-y1)
def text(x,y,s,z=10,f='R',col=BODY,align='l',limit=None):
    s=str(s);wide=width(s,f,z)
    if limit is not None and wide>limit+.5:raise ValueError((s,wide,limit))
    x0=x-(wide if align=='r'else wide*.5 if align=='c'else 0)
    if x0<0 or x0+wide>W+.1:raise ValueError(('page overflow',s,x0,wide))
    C.setFillColor(HexColor(col));C.setFont(f,z);C.drawString(x0,H-y,s)
def para(x,y,s,w=RW,z=11,lead=15.3,f='R',col=BODY):
    buf=''
    for word in s.split():
        trial=buf+' '+word if buf else word
        if width(trial,f,z)>w and buf:
            text(x,y,buf,z,f,col,limit=w);y+=lead;buf=word
        else:buf=trial
    if buf:text(x,y,buf,z,f,col,limit=w);y+=lead
    return y
def section(y,s):text(X,y,s,15,'H',INK,limit=RW)
def title(y,s,z=25):text(X,y,s,z,'H',INK,limit=RW)
def link(x,y,s,url,z=9.4):
    text(x,y,s,z,'B',TEAL)
    w=width(s,'B',z);line(x,y+2,x+w,y+2,TEAL,.35)
    C.linkURL(url,(x,H-y-3,x+w,H-y+z+1),relative=0,thickness=0)
def page(n,subject):
    box(0,0,W,H,WHITE);box(0,0,W,5,TEAL)
    text(X,34,'SOIL VIROMES     /     COMPARATIVE GENOMICS',8.4,'H',TEAL)
    text(W-X,34,subject.upper(),8.4,'B',MUT,'r')
    line(X,46,W-X,46)
    line(X,805,W-X,805)
    text(X,824,'GENOME GAZING 72     /     INDEPENDENT REASSESSMENT',8,'B',MUT)
    text(W-X,824,'21 DEC 2026       •       %02d   /   07'%n,8,'B',MUT,'r')
def finish():C.showPage()
def note(y,h,heading,body,shade=LIGHT,accent=TEAL):
    box(X,y,RW,h,shade,6)
    text(X+14,y+21,heading,11,'H',accent,limit=RW-28)
    end=para(X+14,y+39,body,RW-28,10.4,14.4,'R',INK)
    if end-14>y+h-8:raise ValueError(('note overflow',heading,end,y,h))
def table(y,cols,body,h=23,z=10,accent=()):
    assert abs(sum(c[1] for c in cols)-RW)<.1
    yy=y
    for i,rec in enumerate([[c[0]for c in cols]]+body):
        fill=INK if i==0 else LIGHT if i-1 in accent else BG if i%2 else WHITE
        box(X,yy,RW,h,fill)
        x=X
        for (t,w,al),val in zip(cols,rec):
            f='B'if i==0 or i-1 in accent else 'R'
            sz=min(9.2,z) if i==0 else z
            xx=x+(8 if al=='l'else w-8 if al=='r'else w*.5)
            text(xx,yy+.5*h+.34*sz,val,sz,f,WHITE if i==0 else INK,al,w-13)
            x+=w
        yy+=h
    line(X,yy,W-X,yy)
    return yy
def small(y,s):return para(X,y,s,RW,9.3,12.7,'R',MUT)
def pair(y,a,b,ac,bc):
    for i,(l,v,col)in enumerate([(a,ac,TEAL),(b,bc,BLUE)]):
        x=X+264*i;box(x,y,252,65,BG,5);text(x+12,y+27,l,19,'H',col)
        text(x+12,y+47,v,9.6,'B',MUT,limit=232)

SITES=list(rows(ROOT/'close_comparison/sites.tsv'))
READ=[r for r in rows(OUT/'read_site_support.tsv') if r['panel']=='principal'and r['flank']=='16']
VREAD=[r for r in rows(ROOT/'close_comparison/alleles.tsv') if r['marker']=='V' and r['flank']=='16' and r['run'] in ('SRR14194039','SRR14194067')]
def tally(i):
    g=[r for r in READ if r['site']=='T.'+SITES[i]['T_nt']]
    v=[r for r in VREAD if r['residue']==SITES[i]['residue']]
    return sum(int(a['spots'])for a in g),sum(int(a['exact'])for a in g),sum(int(a['exact']) for a in v),sum(int(a['spots'])for a in v)
assert len(SITES)==7 and [sum(tally(i)[j] for i in range(7))for j in range(4)]==[531,528,1979,1993]
def figure(top):
    # The PDF and web figure share the same coordinates and data.
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1236" height="552" viewBox="0 0 618 276" role="img" aria-labelledby="t d">',
         '<title id="t">Seven aligned capsid positions</title>',
         '<desc id="d">At six positions marker T carries TTACC while V carries a conventional threonine codon. Both have TTACC at position 155.</desc>']
    scale=RW/618
    def rect(x,y,w,h,c,r=0):
        box(X+x*scale,top+y*scale,w*scale,h*scale,c,r*scale)
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{c}"/>')
    def lab(x,y,s,z=11,f='R',col=BODY,center=False):
        text(X+x*scale,top+y*scale,s,z*scale,f,col,'c' if center else 'l')
        font='DejaVu Sans Mono,monospace' if f.startswith('M') else 'Lato,Arial,sans-serif'
        anchor='middle'if center else 'start'
        weight='700'if f in ('B','H','MB') else '400'
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="{font}" font-size="{z}" font-weight="{weight}" fill="{col}">{escape(str(s))}</text>')
    rect(0,0,618,276,BG,8)
    lab(15,24,'Seven aligned positions in two close sequences',16,'H',INK)
    lab(15,43,'Each column is one predicted protein position. Spacing is schematic.',11,'R',MUT)
    labels=[('Position',72),('Marker T',105),('Marker V',141),('Exact in T',175),('Exact in V',196)]
    for s,y in labels:lab(15,y,s,11.8,'B',INK)
    for i,r in enumerate(SITES):
        xx=126+73.5*i;star=r['V']=='TTACC'
        if star:rect(xx-35,55,70,153,'#D6E8E8',5)
        lab(xx,72,r['residue'],12.5,'H',INK,True)
        for word,y in [(r['T'],85),(r['V'],121)]:
            wide=word=='TTACC'
            rect(xx-31.5,y,63,29,TEAL if wide else WHITE,4)
            lab(xx,y+19.5,word,13.2,'MB',WHITE if wide else BLUE,True)
        a,b,c,d=tally(i)
        lab(xx,175,f'{b}/{a}',11.6,'B',INK,True)
        lab(xx,196,f'{c}/{d}',11.6,'B',INK,True)
    rect(15,217,588,.9,LINE)
    lab(15,236,'At position 155 both markers carry TTACC. The other six V words encode threonine.',12,'H',TEAL)
    lab(15,256,'Counts show exact words / spot-sites. The read search allowed 0–10 bases between 16-base flanks.',10.6,'R',MUT)
    svg.append('</svg>')
    Path('figure.svg').write_text('\n'.join(svg)+'\n')

def first():
    page(1,'Study brief')
    text(X,77,'DNA EVIDENCE AND TRANSLATION',9.4,'H',TEAL)
    title(116,'Seven interruptions in a',32)
    title(153,'soil-virus capsid marker',32)
    para(X,186,'The extra DNA bases are present. A close relative has ordinary threonine codons at six of the seven positions. The way the ribosome crosses these sites remains unknown.',RW,14,19,'R',INK)
    figure(246)
    section(512,'What the reads establish')
    y=para(X,535,'All 531 qualifying observations in three principal runs retained five bases. Of these, 528 were exactly TTACC. The close relative had 1,708 triplet observations at the six shorter positions and one conflict between paired reads. Both versions have read support at every position.')
    section(619,'What the comparison adds')
    para(X,642,'A nucleotide alignment finds six two-base gaps without using the TTACC motif. Excluding the seven disputed positions, 372 of 398 amino-acid predictions agree. The earlier negative screen missed the candidate family in its own data.')
    note(703,83,'The limit of the evidence','The results support a change of reading frame in a conserved coding region. DNA alone cannot establish that one tRNA pairs to all five bases at once or that threonine is inserted.',GOLD,AMBER)
    finish()

def close():
    page(2,'01    /    The natural comparison')
    title(87,'Six two-base differences')
    para(X,116,'Two local markers from the same soil survey provide the clearest comparison. T contains seven TTACC words in the proposed frame. V shares one of them. At the six other positions V has ACC or ACG. Both are ordinary threonine codons.')
    pair(170,'1,229 bases','1,217 bases','T   /   putative coding interval 84–1312','V   /   putative coding interval 174–1390')
    section(267,'Position by position')
    tab=[]
    for i,r in enumerate(SITES):
        x,xx,vv,v=tally(i)
        tab.append([r['residue'],r['T_nt'],r['T'],r['V_nt'],r['V'],str(x),f'{vv}/{v}'])
    table(282,[('Position',61,'c'),('T base',61,'r'),('T word',72,'c'),('V base',62,'r'),('V word',72,'c'),('T spots',75,'r'),('V exact / total',113,'r')],tab,h=22.5,accent=(2,))
    small(481,'Coordinates are 1-based on each oriented marker. The highlighted row is shared. Each spot is counted once per site even if both reads cover it. Contig positions are different from these marker positions.')
    section(536,'A comparison that does not assume the word')
    para(X,559,'Two equally good DNA alignments account for the full length difference with six gaps of two bases. Both place five gaps exactly at the proposed boundaries. The remaining gap can start at T320 or T321. The gap placement does not require the tRNA model.')
    para(X,625,'With each disputed word assigned a single unknown position, both models span 405 positions without internal stops. Of 138 differences between ordinary codons, 112 preserve the predicted amino acid. The third base changes most often.')
    note(687,98,'The restored frame shows coding constraint','One selected pair gives dN/dS of 0.114 overall, 0.183 before shared position 155 and 0.085 after it. This supports conservation downstream. The comparison cannot estimate a change in selection across viral lineages.')
    finish()

def raw():
    page(3,'02    /    Read evidence')
    title(87,'What changes with the flanks?')
    para(X,115,'We searched each read for two exact stretches surrounding a site. Any sequence of zero through ten bases could occur between them. The primary rule used 16 bases per side and was recorded before the full seven-site count.')
    a=[r for r in rows(OUT/'read_flank_sensitivity.tsv') if r['panel']=='principal'and r['flank']in ('12','13','15','16','20','30')]
    table(172,[('Bases per side',103,'l'),('Spot-sites',78,'r'),('TTACC',69,'r'),('Substitution',95,'r'),('Shorter',81,'r'),('Conflict',90,'r')],
          [[r[k]for k in ('flank','spot_sites','exact','substitution','shorter','conflicting')]for r in a],accent=(3,),h=23)
    small(353,'At 16 bases the 531 observations come from 277 spots and 206 distinct read pairs. After collapsing identical pairs per site, 390/393 agree exactly. The other three are substitutions.')
    section(405,'The shorter forms matter')
    para(X,429,'With just 12 bases on each side, 152 triplet observations appear at T579 and T1182. All differ from T at additional bases 17–24 away. None matches the corresponding V flanks. They likely come from other sequence backgrounds. Their origin remains open.')
    para(X,492,'A separate search required matches only 17–32 bases away. Of 381 observations, 380 had the expected length. The single two-base deficit had nine differences in the 32 nearer bases. This test cannot locate the exact deletion.')
    section(562,'How much is linked on the same fragment?')
    para(X,585,'The full T footprint and the last site occur together in three spots, representing two distinct read pairs. No spot with the primary flanks joins T655 to T1182. Overlapping reads cover every base of T in all three principal runs. They cannot establish a single long-range haplotype.')
    note(663,118,'A genuine ambiguity at T842','Two short assemblies have C where T has G. With 16-base flanks, 375 spots support the C word and 351 support the G word. With 30-base flanks, 40 support G and none support C. Another spot has T. This base is outside the seven disputed sites and illustrates local sequence mixing.',GOLD,AMBER)
    finish()

def contexts():
    page(4,'03    /    The tRNA search')
    title(87,'Why the original screen missed it')
    para(X,116,'The earlier screen recovered 94.6% of its altered-loop controls. Those controls used previously detected tRNA backbones. That benchmark says little about a family whose body also differs from familiar tRNAs.')
    section(188,'A different search in the same data')
    para(X,212,'We looked for a narrow family of structures on both strands. A stem and surrounding landmarks defined the loop before its bases were examined. Among ten-base loops, we then looked for central GGTAA or CGTAA. The family rule was informed by prior discovery data.')
    pair(275,'8 loci recovered','0 of 8 detected','New family search in the original 11 inputs','Earlier search at its 15-bit cutoff')
    para(X,370,'The recurrent T footprint scores 9.3 bits under the less filtered diagnostic search. The old combined count also mixed raw hits and deduplicated loci. Applying the same rule across the 11 assemblies gives 78,183 loci, of which 67,305 were assessable.')
    section(443,'Two directions of comparison across 20 inputs')
    table(462,[('Starting point',160,'l'),('With candidate',113,'c'),('Comparison',114,'c'),('Outcome',129,'l')],
          [['tRNA-like loci','15 / 20','0 / 116','Capsid match'],
           ['Capsid intervals','3 / 3','1 / 118','Frame change']],h=26,z=10.4)
    small(561,'Top row compares target and other ten-base loops. Bottom row compares distinct well-covered intervals with and without a nearby candidate. The single exception has a proposed distant tRNA in the source.')
    para(X,624,'All three distinct positive intervals in the second row are from discovery material. Outside discovery and the principal inputs, the first comparison still gives 5/5 versus 0/31. These small, selected groups do not estimate prevalence.')
    note(690,92,'Association has more than one explanation','The tRNA sequence and neighboring capsid may be inherited together. A local search may also miss a distant gene. Counting duplicate contigs or related samples as independent origins would overstate the evidence.')
    finish()

def alignments():
    page(5,'04    /    Alignment robustness')
    title(87,'Three sites are especially clear')
    para(X,115,'We asked two programs to find reading-frame changes without a preference for TTACC. The closest uninterrupted homolog places all seven changes exactly in both programs. Agreement weakens in more distant comparisons.')
    text(X,182,'Share of eligible references with a +2 transition within three bases',11.4,'H',INK)
    custom={r['position']:r for r in rows(OUT/'frame_site_summary.tsv') if r['marker']=='top' and r['role']=='focal'and r['mode']=='observed'and r['penalty']=='15'}
    last={r['position']:r for r in rows(OUT/'last_sites.tsv') if r['marker']=='top'and r['role']=='focal'and r['penalty']=='15'}
    box(X,199,RW,249,BG,5)
    text(X+14,222,'T base',9.4,'H',MUT)
    for x,label,col in [(X+82,'Custom alignment',TEAL),(X+305,'LAST',BLUE)]:
        text(x,222,label,10.4,'B',col)
    for i,r in enumerate(SITES):
        p=r['T_nt'];y=248+i*29.3
        text(X+14,y,p,10.5,'B',INK)
        for x,m,k,col in [(X+82,custom,'within_one_codon',TEAL),(X+305,last,'within_three',BLUE)]:
            row=m[p];n=int(row['eligible']);v=int(row[k])
            box(x,y-9.2,130,9,LINE,2);box(x,y-9.2,130*v/n,9,col,2)
            line(x+91,y-12,x+91,y+2,INK,.62)
            text(x+177,y,str(v)+'/'+str(n),9.6,'B',INK,'r')
    small(467,'Small vertical ticks mark 70% agreement. Both programs use a frame-change cost of 15. Eligibility depends on alignment coverage. T550, T579 and T1182 pass in both programs.')
    section(522,'Strong evidence for a shift, less for its exact position')
    para(X,546,'In all 32 comparisons the custom model scores better when frame changes are allowed. The median gain is 304.5 points and remains 289.5 with the seven sites masked. In 992 directed comparisons among ordinary, uninterrupted spans, the median gain is zero and the maximum is three.')
    para(X,626,'With the site boundaries supplied in advance, five bases score better than three in 221 of 224 comparisons. A five-base model beats all four alternatives in 175. These repeated comparisons share the same seven positions.')
    note(691,91,'What a high score can tell us','The flanking sequences fit a conserved protein better after a frame correction. Scores depend on the references and alignment model. They do not measure a ribosome’s movement or count the base pairs it forms.',GOLD,AMBER)
    finish()

def biology():
    page(6,'05    /    Mechanistic limits')
    title(87,'What the tRNA models can tell us')
    para(X,115,'A predicted tRNA-like gene is several steps removed from an active molecule. We checked independent callers, folding models and ordinary tRNA sequences to assess how much the proposed loop contributes.')
    section(188,'The structure is uncertain')
    para(X,212,'Two independent callers assigned Thr(GGT) in the same two overlapping records, which share a body sequence. The general tRNAscan-SE model flags both as pseudogenes. Other family members lack consistent anticodon calls.')
    pair(275,'3 of 14','26 of 28','Candidates with the proposed hairpin','Host Thr sequences with the usual hairpin')
    small(360,'Counts refer to unconstrained minimum-energy folds at 37 °C. For the recurrent T body the modeled probability of the specified hairpin is about 1.5%. These calculations use isolated DNA-derived sequences.')
    para(X,418,'In 43 host-clade genomes, 43 of 44 ordinary Thr(GGT) genes and all 48 Thr(CGT) genes encode AA at positions 37–38. The letters alone say little about modification or extended pairing.')
    section(487,'Marine variants give a separate test')
    para(X,511,'A translated-flank check at a putative marine capsid position found complementary words in 198 of 207 paired observations. With both words at Q20 or better, 164 of 166 matched. A separate nucleotide-flank check also found matches, with 79 of 90 complementary.')
    para(X,588,'We found GGTCA linked to TGACC in 30 spots, including the discovery reads. We did not recover the reciprocal GGTTA with TAACC at this position in the translated-flank check. The other frequent pair also changes the final triplet. This leaves the role of the extra two bases open.')
    note(681,102,'The key distinction','A five-base DNA interval can occupy the place of one codon in an alignment. Whether it is read through simultaneous five-base pairing, triplet decoding with a shift, or another mechanism remains unmeasured.',GOLD,AMBER)
    finish()

def methods():
    page(7,'06    /    Evidence and sources')
    title(87,'Scope and reproducibility')
    para(X,115,'This exploratory computational study used public environmental sequences and archived analysis outputs. It recovered a candidate pattern in the cited runs. It did not establish the identity of an entire 21-kb virus or repeat the complete lineage survey.')
    table(169,[('Dataset',170,'l'),('Records or spots',138,'r'),('DNA bases',139,'r'),('Inputs',69,'r')],
      [['Soil assemblies','157,572,743','29,152,487,278','20'],
       ['Soil paired reads','1,082,036,615','325,684,724,090','14'],
       ['Peat paired reads','601,583,896','181,678,336,592','7'],
       ['Marine paired reads','466,365,560','131,768,289,720','3']],h=23)
    small(304,'Assemblies and paired reads overlap. Neither files nor spots should be added across these rows to count independent samples. No qualifying footprint was detected in the seven raw peat libraries.')
    section(359,'Markers and checks')
    para(X,383,'The principal runs are SRR14194035, SRR14194062 and SRR14194065. The same T sequence also occurs in SRR14194037. V is shared by SRR14194039 and SRR14194067. We limited searches around a tRNA footprint to a capsid-sized region in each direction and retained alternative paths with read support.')
    para(X,464,'The original source informed accession and motif choices. The follow-up plan records which comparisons were added after seeing results. The AI subagents Sol 6.1 and Luna checked the search calibration, caller outputs, folds, reading-frame alignments and counting code.')
    section(542,'Study materials')
    para(X,565,'The accompanying bundle includes FINDINGS.md with detailed methods, REPRODUCE.md with run instructions, and tabular observations, quality checks, input hashes, scripts and tests. The large raw sequencing archives are excluded.')
    section(642,'Selected sources')
    refs=[('Original conjecture and its scope','https://conjectures.claude.com/genome-gazing/72'),
          ('Soil virome project and sample descriptions','https://www.nature.com/articles/s41467-022-33771-2'),
          ('Logan assembly resource','https://docs.logan-search.org/'),
          ('Nei & Gojobori on synonymous and nonsynonymous differences','https://pubmed.ncbi.nlm.nih.gov/3444411/'),
          ('Gamper et al. on triplet pairing and subsequent frameshifting','https://pubmed.ncbi.nlm.nih.gov/33436566/')]
    for j,(label,url) in enumerate(refs):
        text(X,667+j*24,'0'+str(j+1),9,'H',MUT)
        link(X+25,667+j*24,label,url,10.5)
    finish()
if __name__=='__main__':
    first();close();raw();contexts();alignments();biology();methods()
    C.save()
