"""Preserve the original study packets and measured results; guard postpublication cleanup."""
import argparse, hashlib, json, os, shutil, stat, sys, tarfile
from pathlib import Path
ROOT=Path('/tmp/omicsmatic-ehdn-study-20261208')
DEST=Path.home()/'.local/share/omicsmatic/expansionhunter-denovo/study-v1'
JAR='fbf2b792837cf389becf7b17c75092c74feeae8e36e8fda9260db284e60bed0f'
def digest_stream(f):
    h=hashlib.sha256()
    while block:=f.read(4<<20):h.update(block)
    return h.hexdigest()
def sha(p):
    with p.open('rb') as f:return digest_stream(f)
def write(p,data):p.write_text(json.dumps(data,indent=2)+'\n')
def expected():
    paths=set(ROOT.glob('STUDY-*.json'))|set(ROOT.glob('study_*.py'))
    paths.add(ROOT/'ncbi_entrez.py');paths.update(ROOT.glob('*-target.bed'));paths.update([ROOT/'FGF14-pure-max.json',ROOT/'P179-S1.tsv'])
    ref=json.loads((ROOT/'STUDY-REFERENCES.json').read_bytes());source=ROOT/'refs'
    assert len(ref['objects'])==7 and sha(source/'GRCh38-chr13.fa')==ref['reference_fasta_sha256']
    extra={ROOT/'P179-S1.tsv',ROOT/'as_printed/candidates.tsv'}
    for item in ref['objects']:
        matches=[p for p in [*extra,*(source.iterdir())] if p.name==item['restore'][-1]]
        assert len(matches)==1 and sha(matches[0])==item['sha256'] and item['complete_generation_readback']
    previous=Path.home()/'.local/share/omicsmatic/expansionhunter/study-v1'
    inv=previous/'inventory.json';assert sha(inv)=='f83af6853384ec095eafc2440ba16b9c3a78f7d14f4149860b2d57ad04152835'
    inventory=json.loads(inv.read_bytes());assert sha(previous/'p179-expansionhunter-study.tar.gz')=='9c98f0d9e2be6ac48978452e93663f9be25e8a5c50670f1cf28685be4f54b57c'
    for p in (ROOT/'panel').rglob('*'):
        if p.is_file():assert sha(p)==inventory[str(p.relative_to(ROOT))][1]
    for name in ('HPRC-labels.ra','HPRC-FGF14.maf','FGF14-haplotypes.json','P179-ZFHX3-hg19.json','PMC10806739.1.xml','mmc1.pdf','supplement.txt'):
        paths.add(source/name)
    for branch in ('profiles','as_printed','one_based_closed','analysis','native','refs/assembly-contigs'):
        paths.update(p for p in (ROOT/branch).rglob('*') if p.is_file() and (p.suffix!='.log' or branch=='analysis'))
    assert len(list((ROOT/'profiles').glob('*/*/default.str_profile.json')))==130
    assert all(p.is_file() and not p.is_symlink() for p in paths)
    return sorted(paths)
def verify_private():
    inv=DEST/'inventory.json';records=json.loads(inv.read_text())
    tar=DEST/'p179-denovo-study.tar.gz'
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
    for name in ('STUDY-REFERENCES.json','STUDY-PUBLISHED.json'): assert json.loads((ROOT/name).read_text())['status']=='PASS'
    DEST.mkdir(parents=True,mode=0o700,exist_ok=True)
    target=DEST/'p179-denovo-study.tar.gz'
    assert not target.exists() and not (DEST/'inventory.json').exists()
    records={}
    with tarfile.open(target,'w:gz',compresslevel=2) as f:
        for p in expected():
            name=str(p.relative_to(ROOT));records[name]=[p.stat().st_size,sha(p)];f.add(p,arcname=name,recursive=False)
    write(DEST/'inventory.json',records)
    _,verified=verify_private();assert verified==records
    receipt=dict(status='PASS',files=len(records),uncompressed_bytes=sum(v[0] for v in records.values()),private_archive_bytes=target.stat().st_size,private_archive_sha256=sha(target),inventory_sha256=sha(DEST/'inventory.json'),all_members_verified_by_complete_readback=True,contents='P179 source documents and tables, new regional public reference donor alignments, original versioned assembly slices, direct discovery profiles and cohort results, native comparisons and explicitly retained no-results. Prior ZFHX3 input reads retain the previously verified ExpansionHunter private archive and inventory.',recovery='Authorized host, ~/.local/share/omicsmatic/expansionhunter-denovo/study-v1/p179-denovo-study.tar.gz and inventory.json. Use study_storage.py verify to check every member.')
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
