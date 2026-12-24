#!/usr/bin/env python3
"""Read matching contigs from the single-line DNA databases and validate coordinates."""
import argparse,concurrent.futures,shutil
from study_common import WORK
def collect(p):
    stem=p.stem
    options=[WORK/'survey'/f'{stem}.fna.long',WORK/'more'/f'{stem}.long']
    seqfile,=[x for x in options if x.exists()]
    out=p.parent/'seq'/(stem+'.fa')
    targets={f.split()[0]:int(f.split()[-1]) for f in p.read_text().splitlines()}
    wanted={x.encode():n for x,n in targets.items()}
    with out.open('wb') as o, seqfile.open('rb') as f:
        for line in f:
            if not wanted: break
            if line.startswith(b'>'):
                tag=line[1:].split()[0]
                continue
            if tag in wanted:
                assert len(line.strip())==wanted.pop(tag)
                o.write(b'>'+tag+b'\n'+line.strip().upper()+b'\n')
        assert not wanted,(p,len(wanted))
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('family',choices=['top','secondary'])
    folder=WORK/parser.parse_args().family
    (folder/'seq').mkdir(exist_ok=True,parents=True)
    with concurrent.futures.ProcessPoolExecutor(5) as pool, (folder/'all.fa').open('wb') as out:
        for path in pool.map(collect,sorted(folder.glob('*.hits'))):
            with path.open('rb') as x:shutil.copyfileobj(x,out)
if __name__=='__main__':main()
