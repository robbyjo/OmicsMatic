"""Preserve the original study packets and measured results; guard postpublication cleanup."""
import argparse, hashlib, json, os, shutil, stat, sys, tarfile
from pathlib import Path
ROOT=Path('/tmp/omicsmatic-reviewer-study-20261208')
DEST=Path.home()/'.local/share/omicsmatic/reviewer/study-v1'
JAR='53083de4e9958af0e85a48b7388bc77ede3e851e76a28ce30e5741497fb7aa0c'
def digest_stream(f):
    h=hashlib.sha256()
    while block:=f.read(4<<20):h.update(block)
    return h.hexdigest()
def sha(p):
    with p.open('rb') as f:return digest_stream(f)
def write(p,data):p.write_text(json.dumps(data,indent=2)+'\n')
def expected():
    paths=set(ROOT.glob('STUDY-*.json'))|set(ROOT.glob('study_*.py'))
    ref=json.loads((ROOT/'STUDY-REFERENCES.json').read_bytes())
    assert len(ref['objects'])==4
    for item in ref['objects']:
        assert sha(ROOT/'refs'/item['restore'][-1])==item['sha256'] and item['complete_generation_readback']
    from study_restore import OLD,ARCH,INV
    assert sha(OLD/'p179-expansionhunter-study.tar.gz')==ARCH and sha(OLD/'inventory.json')==INV
    prior=json.loads((OLD/'inventory.json').read_bytes())
    for p in [*(ROOT/'panel').rglob('*'),*(ROOT/'refs').iterdir()]:
        name=str(p.relative_to(ROOT))
        if p.is_file()and name in prior:assert sha(p)==prior[name][1]
    paths.add(ROOT/'private-control.json')
    for design in ['direct','split']:
        for d in (ROOT/design).iterdir():
            for p in d.iterdir():
                if p.is_file() and p.suffix!='.log':paths.add(p)
            pack=ROOT/'package'/design/d.name
            for ext in ['ZFHX3.svg','metrics.tsv','phasing.tsv']:
                assert sha(d/('pileup.'+ext))==sha(pack/'original/original'/('plot.'+ext))
            for sub in ['graph-evidence','pileup-summary']:
                paths.update((pack/sub).glob('*.tsv'))
    assert len(list((ROOT/'direct').glob('*/pileup.ZFHX3.svg')))==len(list((ROOT/'split').glob('*/pileup.ZFHX3.svg')))==91
    assert all(p.is_file() and not p.is_symlink() for p in paths)
    return sorted(paths)
def verify_private():
    inv=DEST/'inventory.json';records=json.loads(inv.read_text())
    tar=DEST/'p179-reviewer-study.tar.gz'
    with tarfile.open(tar,'r|gz') as f:
        found=set()
        for entry in f:
            assert entry.name in records and entry.name not in found
            size,h=records[entry.name];assert entry.isfile() and entry.size==size
            assert digest_stream(f.extractfile(entry))==h,entry.name
            found.add(entry.name)
        assert found==set(records)
    return tar,records
def retain():
    assert ROOT.resolve()==ROOT
    assert json.loads((ROOT/'STUDY-PACKAGE.json').read_text())['jar_sha256']==JAR
    for name in ('STUDY-REFERENCES.json','STUDY-FIGURES.json'): assert json.loads((ROOT/name).read_text())['status']=='PASS'
    DEST.mkdir(parents=True,mode=0o700,exist_ok=True)
    target=DEST/'p179-reviewer-study.tar.gz'
    assert not target.exists() and not (DEST/'inventory.json').exists()
    records={}
    with tarfile.open(target,'w:gz',compresslevel=2) as f:
        for p in expected():
            name=str(p.relative_to(ROOT));records[name]=[p.stat().st_size,sha(p)];f.add(p,arcname=name,recursive=False)
    write(DEST/'inventory.json',records)
    _,verified=verify_private();assert verified==records
    receipt=dict(status='PASS',files=len(records),uncompressed_bytes=sum(v[0] for v in records.values()),private_archive_bytes=target.stat().st_size,private_archive_sha256=sha(target),inventory_sha256=sha(DEST/'inventory.json'),all_members_verified_by_complete_readback=True,contents='182 public reference-control haplotype plots and paired phasing/metrics outputs, native graph/position tables, sorted graph inputs and second-model genotype inputs, plus independent clinical-image and assembly verification. Byte-identical packaged original renderings are represented once. The previously verified ExpansionHunter archive retains the original study PDF/XML, independent participant source data and orthogonal assembly inputs. Source genome and both graph design references are version pinned in GCS.',recovery='Authorized host, ~/.local/share/omicsmatic/reviewer/study-v1/p179-reviewer-study.tar.gz and inventory.json. Use study_storage.py verify to check every member.')
    write(ROOT/'STUDY-PRIVATE-RETENTION.json',receipt)
    shutil.copy2(ROOT/'study_storage.py',DEST/'study_storage.py')
    shutil.copy2(ROOT/'study_restore.py',DEST/'study_restore.py')
    shutil.copy2(ROOT/'STUDY-PRIVATE-RETENTION.json',DEST/'STUDY-PRIVATE-RETENTION.json')
    tree={str(p.relative_to(ROOT)):[p.stat().st_size,p.stat().st_mtime_ns] for p in ROOT.rglob('*') if p.is_file()}
    write(DEST/'scratch-files.json',tree)
def cleanup(commit):
    assert len(commit)==40 and all(c in '0123456789abcdef' for c in commit)
    assert ROOT.resolve()==ROOT and not ROOT.is_symlink() and ROOT.parent==Path('/tmp')
    ref=json.loads((ROOT/'STUDY-REFERENCES.json').read_text());assert all(x['complete_generation_readback'] for x in ref['objects'])
    tar,records=verify_private()
    receipt=json.loads((DEST/'STUDY-PRIVATE-RETENTION.json').read_bytes())
    assert sha(tar)==receipt['private_archive_sha256'] and sha(DEST/'inventory.json')==receipt['inventory_sha256']
    files=list(ROOT.rglob('*'));assert all(not p.is_symlink() and not p.is_mount() for p in files)
    actual={str(p.relative_to(ROOT)):[p.stat().st_size,p.stat().st_mtime_ns] for p in files if p.is_file()}
    assert actual==json.loads((DEST/'scratch-files.json').read_text())
    for proc in Path('/proc').glob('[0-9]*'):
        if proc.name==str(os.getpid()):continue
        try:
            links=[proc/'cwd',proc/'exe',*list((proc/'fd').iterdir())]
        except (PermissionError,FileNotFoundError):continue
        for link in links:
            try:val=os.readlink(link)
            except OSError:continue
            assert not (val==str(ROOT) or val.startswith(str(ROOT)+'/')),f'active process {proc.name}'
    allocated=sum(p.lstat().st_blocks for p in [ROOT,*files])*512
    os.sync();before=shutil.disk_usage(ROOT.parent).free
    shutil.rmtree(ROOT)
    os.sync();after=shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists() and sha(tar)==receipt['private_archive_sha256']
    write(DEST/'STUDY-CLEANUP.json',dict(status='PASS',publication_commit=commit,removed_root=str(ROOT),removed_files=len(actual),removed_allocated_bytes=allocated,free_space_before=before,free_space_after=after,measured_free_space_change=after-before,private_originals_and_study_verified=True,shared_reference_generations_verified=len(ref['objects']),private_scientific_files_retained=len(records),private_recovery='See STUDY-PRIVATE-RETENTION.json and STUDY-REFERENCES.json.',active_process_or_symlink=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['retain','verify','cleanup']);p.add_argument('--published-commit');a=p.parse_args()
    if a.action=='retain':retain()
    elif a.action=='verify':verify_private()
    else:cleanup(a.published_commit)
