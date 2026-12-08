"""Preserve the original study packets and measured results; guard postpublication cleanup."""
import argparse, hashlib, json, os, shutil, stat, sys, tarfile
from pathlib import Path
ROOT=Path('/tmp/omicsmatic-delly-study-20261208')
DEST=Path.home()/'.local/share/omicsmatic/delly/study-v1'
JAR='0bce364b532266bb944804c99f402a2b6fd0cd4abecc8aa8e56bf5c9e2ca2b18'
def digest_stream(f):
    h=hashlib.sha256()
    while block:=f.read(4<<20):h.update(block)
    return h.hexdigest()
def sha(p):
    with p.open('rb') as f:return digest_stream(f)
def write(p,data):p.write_text(json.dumps(data,indent=2)+'\n')
def expected():
    fixed=['STUDY-PUBLISHED.json','STUDY-PANEL.json','STUDY-SEQC2.json','STUDY-NATIVE.json','STUDY-INTAKE.json','STUDY-REFERENCES.json','STUDY-BCF-PATH.json']
    paths={ROOT/n for n in fixed}
    paths.update(ROOT.glob('study_*.py'))
    refs=ROOT/'refs'
    paths.update(p for p in refs.rglob('*') if p.is_file() and p.name not in {'ea-delly.vcf.gz','pypdf.whl','SEQC2-GRCh38.d1.vd1.chr21.fa.gz','13059_2022_2816_MOESM4_ESM.xlsx'})
    assert sha(refs/'ea-delly.vcf.gz')==sha(refs/'tumor.illumina.delly.EA_T_1.vcf.gz')
    for branch in ('seqc','paper','portal-browser'):
        paths.update(p for p in (ROOT/branch).rglob('*') if p.is_file())
    paths.update(p for p in (ROOT/'native-final').rglob('*') if p.is_file() and (p.name in ('calls.vcf','evidence.tsv','summary.tsv','manifest.yaml','analysis-status.json','run-manifest.json','manifest.json','WARNINGS.md') or p.parent==ROOT/'native-final'))
    paths.update(ROOT/'panel'/n for n in ('sites.vcf','sites.bcf','sites.bcf.csi','genotypes.bcf','genotypes.bcf.csi','genotypes.vcf','genotype.log','scope.json','windows.bed'))
    paths.update((ROOT/'panel').glob('*/slice.sam'))
    paths.update((ROOT/'panel').glob('*/slice.bam'))
    paths.update((ROOT/'panel').glob('*/slice.bam.bai'))
    paths.update((ROOT/'panel').glob('*/slice.meta.json'))
    paths.update((ROOT/'panel').glob('*/source.*'))
    paths.update(ROOT/n for n in ('native/joint.delly.log','native-run.log','native-absolute/STUDY-NATIVE.json'))
    assert sum(p.name=='slice.sam' for p in paths)==22
    assert all(p.is_file() and not p.is_symlink() for p in paths)
    return sorted(paths)
def verify_private():
    inv=DEST/'inventory.json';records=json.loads(inv.read_text())
    tar=DEST/'p042-and-seqc2-study.tar.gz'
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
    assert json.loads((ROOT/'STUDY-NATIVE.json').read_text())['jar_sha256']==JAR
    for name in ('STUDY-REFERENCES.json','STUDY-BCF-PATH.json'): assert json.loads((ROOT/name).read_text())['status']=='PASS'
    DEST.mkdir(parents=True,mode=0o700,exist_ok=True)
    target=DEST/'p042-and-seqc2-study.tar.gz'
    assert not target.exists() and not (DEST/'inventory.json').exists()
    records={}
    with tarfile.open(target,'w:gz',compresslevel=2) as f:
        for p in expected():
            name=str(p.relative_to(ROOT));records[name]=[p.stat().st_size,sha(p)];f.add(p,arcname=name,recursive=False)
    write(DEST/'inventory.json',records)
    _,verified=verify_private();assert verified==records
    receipt=dict(status='PASS',files=len(records),uncompressed_bytes=sum(v[0] for v in records.values()),private_archive_bytes=target.stat().st_size,private_archive_sha256=sha(target),inventory_sha256=sha(DEST/'inventory.json'),all_members_verified_by_complete_readback=True,contents='Original source packet and 11 published tumor-normal VCFs, unfiltered regional alignment extracts, exact reduced inputs and source-software genotypes, Figure 3 original-code replay, native adjudications, source evidence and verified restoration references.',recovery='Authorized host, ~/.local/share/omicsmatic/delly/study-v1/p042-and-seqc2-study.tar.gz and inventory.json. Use study_storage.py verify to check every member.')
    write(ROOT/'STUDY-PRIVATE-RETENTION.json',receipt)
    shutil.copy2(ROOT/'study_storage.py',DEST/'study_storage.py')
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
