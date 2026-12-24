#!/usr/bin/env python3
"""Provenance of public reads/assemblies. Checksums pin changing URLs.
No account, credentials or uploads. Existing files are verified in place.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, subprocess, zipfile
from collections import Counter
from study_common import WORK,OUT,PRIMARY,PEAT,rows,table
P=Path('results/provenance')
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
    return h.hexdigest()
def manifest():
    data=[];meta={}
    for line in (P/'input_digests.sha256').read_text().splitlines():
        sha,path=line.split()
        p=Path(path);run=p.name.split('.')[0];src=''
        if path.endswith('sra'):
            panel='peat' if run in PEAT else 'marine' if run in ('SRR1217461','SRR7467835','SRR7467836')else 'soil'
            url=f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
            kind=panel+'_reads'
        elif path.endswith('zst'):
            panel='marine' if 'study_marine' in path else 'peat' if run in PEAT else 'soil'
            url=f'https://logan-pub.s3.amazonaws.com/c/{run}/{run}.contigs.fa.zst'
            kind=panel+'_logan'
        elif path.endswith('RF00005.cm'):
            kind='rfam';url='https://rfam.org/family/RF00005/cm';run='RF00005'
        elif path.endswith('all_soil_phage.fna'):
            kind='lvd';url='https://ndownloader.figshare.com/files/35072695';run='19740130'
        elif path.endswith('viral.1.protein.faa.gz'):
            kind='protein';url='https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.protein.faa.gz';run='viral.1'
        elif 'Ga0528480_contigs' in path:
            kind='jgi_local';url='';run='3300051193'
        else:raise ValueError(path)
        if kind.endswith(('reads','logan')):
            ena=WORK/(panel if panel!='soil' else '')/(run+'.ena.tsv')
            row=next(rows(ena))
            assert row['run_accession']==run
            meta[run]=dict(panel=panel,**row)
        data.append(dict(accession=run,kind=kind,path=path,sha256=sha,source=url))
    table(P/'inputs.tsv',data)
    table(P/'ena.tsv',[meta[k]for k in sorted(meta)])
    print(Counter(r['kind']for r in data))
def fetch(kinds,check):
    for r in rows(P/'inputs.tsv'):
        if r['kind'] not in kinds and r['accession'] not in kinds:continue
        p=Path(r['path']);p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists():
            if digest(p)!=r['sha256']:raise ValueError(f'Checksum mismatch for {p}. Existing file retained.')
            print(p,'verified',flush=True)
            continue
        if check:raise FileNotFoundError(p)
        if not r['source']:raise FileNotFoundError(f'{p} must be provided separately from JGI. See REPRODUCE.md.')
        temp=p.with_name(p.name+'.download')
        subprocess.run(['curl','-fsSL','--retry','4','--connect-timeout','20','--max-time','7200',
                        '-o',str(temp),r['source']],check=True)
        if digest(temp)!=r['sha256']:
            raise ValueError(f'Current release differs from snapshot for {p}. New file remains at {temp}.')
        temp.rename(p)
        print(p,'downloaded and verified',flush=True)
def metadata():
    dest={'peat':WORK/'peat','soil':WORK,'marine':WORK/'marine'}
    for r in rows(P/'ena.tsv'):
        d=dest[r.pop('panel')];d.mkdir(parents=True,exist_ok=True)
        key=r['run_accession']
        p=d/(key+'.ena.tsv')
        if p.exists():
            assert next(rows(p))==r
        else:table(p,[r])

def restore_screen():
    """Unpack only the listed observations. Never overwrite a local input."""
    listed={r['path'] for r in rows('results/screen_audit/input_manifest.tsv')
            if r['path'].startswith('work/peat_trna/') and r['path'].endswith(('.tsv','.tbl'))}
    with zipfile.ZipFile(P/'screen_observations.zip') as archive:
        if set(archive.namelist())!=listed:
            raise ValueError('Historical input list differs from the manifest')
        for name in sorted(listed):
            p=Path(name)
            if '..' in p.parts or (Path.cwd()/'work/peat_trna').resolve() not in p.resolve().parents:
                raise ValueError(name)
            p.parent.mkdir(parents=True,exist_ok=True)
            data=archive.read(name)
            if p.exists():
                local=p.read_bytes()
                if local!=data and local.replace(str(Path.cwd()).encode(),b'.')!=data:
                    raise ValueError(f'Conflicting file retained at {p}')
            else:
                with p.open('xb') as f:f.write(data)
    print('Restored',len(listed),'historical tables')

def restore_controls():
    folder=WORK/'control'
    folder.mkdir(parents=True,exist_ok=True)
    for kind in ('host','myxo'):
        for suffix in ('.stats','.tsv'):
            p=folder/(kind+suffix)
            data=((P/p.name).read_bytes() if suffix=='.stats' else
                  gzip.decompress((P/(p.name+'.gz')).read_bytes()))
            if p.exists():
                if p.read_bytes()!=data:raise ValueError(f'Conflicting file retained at {p}')
            else:
                with p.open('xb') as f:f.write(data)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--manifest',action='store_true',help='Compile original checksums and archived metadata')
    p.add_argument('--metadata',action='store_true',help='Restore archived ENA input tables')
    p.add_argument('--screen',action='store_true',help='Restore archived historical search observations')
    p.add_argument('--controls',action='store_true',help='Restore cellular comparator scans')
    p.add_argument('--check',action='store_true',help='Verify files only, no download')
    p.add_argument('kinds',nargs='*',help='One or more kinds or individual run accessions from inputs.tsv')
    args=p.parse_args()
    if args.manifest:manifest()
    if args.metadata:metadata()
    if args.screen:restore_screen()
    if args.controls:restore_controls()
    if args.kinds:
        legal={r[k]for k in ('kind','accession') for r in rows(P/'inputs.tsv')}
        if set(args.kinds)-legal:p.error('unknown input identifier')
        fetch(args.kinds,args.check)
