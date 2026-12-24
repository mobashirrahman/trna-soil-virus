#!/usr/bin/env python3
"""Build a deterministic portable study from an explicit set of deliverables."""
import hashlib
from pathlib import Path
import zipfile

OUTPUT=Path('report/soil-virus-study.zip')
GITHUB='https://github.com/mobashirrahman/trna-soil-virus'
PANELS=('replication extension close_comparison capsid_first provenance marine '
        'peat_raw site_chains caller_audit fold_audit host_audit myxo_audit screen_audit').split()
SCRIPTS=('ac_loop audit_callers audit_folds audit_hosts audit_myxo audit_screen capsid_first '
         'check_alignment check_flanks close_alignment close_reads collect_contexts collect_hits '
         'compare_frames lift_tbl linked_counts linked_phase local_targets loop_len make_loop_ctrl '
         'marine_compare marine_extract marine_pairs marine_probe marker_audit motif_windows '
         'neighborhoods package_study peats phase_compare read_tables read_targets report_study '
         'score_loop_ctrl select_references spot_check study_common study_inputs summarize_bodies '
         'trna_screen_report verify_study').split()


def selected():
    for name in ('README.md','FINDINGS.md','HANDOVER.md','EXPERIMENT_PLAN.md','REPRODUCE.md',
                 'requirements-study.txt','figure.svg','report/soil-virus-study.pdf',
                 'work/peat_trna/run_full.sh','work/peat_trna/run_cited.sh'):
        yield Path(name)
    for name in SCRIPTS:
        yield Path('scripts')/(name+'.py')
    for mask in ('scripts/*.cpp','scripts/*.sh','tests/test_*.py'):
        yield from Path('.').glob(mask)
    for panel in PANELS:
        base=Path('results')/panel
        yield from (p for p in base.iterdir() if p.is_file())
    for name in ('*.tsv','*.ss'):
        yield from Path('results/host_audit/raw').glob(name)
    yield from (p for p in Path('results/fold_audit/temperature25').iterdir() if p.is_file())


def portable(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError(path)
    data=path.read_bytes()
    if path.parent==Path('.') and path.suffix=='.md':
        data=data.replace(b'](archive/',(']('+GITHUB+'/blob/main/archive/').encode())
        data=data.replace(b'](report/soil-virus-study.zip)',(']('+GITHUB+'/raw/main/report/soil-virus-study.zip)').encode())
    if path.parent==Path('work/peat_trna'):
        # These historical files are metadata for the screen audit.
        data=b'\n'.join(b'export PATH="$PWD/env/bin:$PATH"' if s.startswith(b'export PATH=/ho' + b'me/')
                        else b'# Run from the repository root.' if s.startswith(b'cd /ho' + b'me/') else s
                        for s in data.split(b'\n'))
    if b'/ho' + b'me/' in data or b'-----BEGIN ' + b'PRIVATE KEY' in data:
        raise ValueError(f'Check potentially private content in {path}')
    return data


def add(z,filename,data):
    zi=zipfile.ZipInfo('soil-virus-study/'+filename,(2026,12,24,0,0,0))
    zi.external_attr=(0o100755 if filename.endswith('.sh') else 0o100644)<<16
    z.writestr(zi,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=7)


def main():
    hashes=[]
    tmp=OUTPUT.with_suffix('.tmp')
    with zipfile.ZipFile(tmp,'w') as z:
        for path in sorted(set(selected())):
            data=portable(path)
            add(z,path.as_posix(),data)
            hashes.append(hashlib.sha256(data).hexdigest()+'  '+path.as_posix()+'\n')
        add(z,'SHA256SUMS',''.join(hashes).encode())
    with zipfile.ZipFile(tmp) as z:
        bad=z.testzip()
        if bad:raise ValueError(bad)
    tmp.replace(OUTPUT)
    print(len(hashes),'files plus checksums,',OUTPUT.stat().st_size,'bytes')
    print(hashlib.sha256(OUTPUT.read_bytes()).hexdigest(),OUTPUT)


if __name__=='__main__':
    main()
