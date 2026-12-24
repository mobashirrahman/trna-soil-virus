"""Common I/O for the observational replication. Paths are from the repository root."""
from pathlib import Path
import csv
import hashlib

WORK=Path('work/reassessment')
OUT=Path('results/replication')
PRIMARY=('SRR14194035','SRR14194062','SRR14194065')
PEAT=('SRR35912867','SRR8676597','SRR8839596','SRR8839730','SRR8694729','SRR8839588','SRR8693972')
ORIGINAL=PRIMARY+('SRR34877076',)+PEAT
JGI='Ga0528480_contigs'
FOCUS='SRR34877076_70939'
SITES=(5872,5925,6332,6370,6519,6545,6937)
def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def oriented(seq,strand):
    assert strand in ('+','-')
    return seq if strand=='+' else rc(seq)
def index1(i,n,strand):
    """Convert 0-based oriented index into 1-based position on the original sequence."""
    return i+1 if strand=='+' else n-i
def rows(p):
    with open(p) as f:
        yield from csv.DictReader(f,delimiter='\t')
def table(p,data,fields=None):
    data=iter(data)
    if fields is None:
        first=next(data)
        fields=list(first)
    else:
        first=None
    with open(p,'w') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=fields,lineterminator='\n')
        w.writeheader()
        if first is not None: w.writerow(first)
        w.writerows(data)
def fasta(p):
    name=None
    with open(p) as f:
        for line in f:
            if line.startswith('>'):
                if name: yield name,''.join(seq).upper()
                name,seq=line[1:].split()[0],[]
            else: seq.append(line.strip())
    if name: yield name,''.join(seq).upper()
def target(r):
    s=r['loop']
    return len(s)==10 and any(s[i:i+5] in ('GGTAA','CGTAA') for i in [2,3])
def identify(s):
    return hashlib.sha256(s.encode()).hexdigest()[:12]
def subset():
    """Primary structural choices plus a prespecified one-criterion sensitivity set."""
    for p in sorted((WORK/'bodies').glob('*.tsv')):
        for r in rows(p):
            if target(r): yield dict(assembly=p.stem,**r)

def executable(name):
    """Prefer the repository environment if present, otherwise search PATH."""
    p=Path("env/bin")/name
    return str(p) if p.is_file() else name
