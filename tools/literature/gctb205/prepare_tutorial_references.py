"""Prepare complete immutable public GCTB tutorial sources and mirror exact GCS generations.

No software installation, genotype filtering, simulation or model analysis occurs.
Run on the already authorized GCS host, with its own private credentials.
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import urllib.request

COMMIT='cc7fa7d765c83a89c6375946cf77fe50ba1a317e'
ROWS={
 'tutorial/data/1000G_eur_chr22.bed':(1514113,'27c79686479ea84339cf57f04ed4028b107c2b9a'),
 'tutorial/data/1000G_eur_chr22.bim':(443753,'3fc991407a5ad129e46e543c5c312b96229c458d'),
 'tutorial/data/1000G_eur_chr22.fam':(9450,'833ee39366e18cb57af1dc5f440a8d5c3dbf1dab'),
 'tutorial/data/1000G_eur_chr22.freq':(476873,'b30e30a72a35163acc392f8cf3c447b7c47b7663'),
 'tutorial/data/ref_b37_1588blocks.pos':(40058,'dc04487f01cd99bb567348013a3625d8cdfc9344'),
 'tutorial/GCTB_tutorial.Rmd':(11413,'22493ef2897306103dd95fb01f96eb0c604aae6a'),
 'LICENSE':(1066,'e14b695cfa4294ab5808a8d0281a3b89480964f7'),
 'README.md':(5304,'9ba2165504fdb014bc00dc180ece3c069610457f')}


def prepare(out,helper,approved):
    assert not out.exists()and out.parent.is_dir()
    assert approved=='gs://fhs-data/joehanes/omicsmatic/'
    out.mkdir(mode=0o700);files=out/'files';files.mkdir()
    plan=dict(operation='Full original immutable tutorial reference preparation only',source_repository='jianzeng/GCTB',commit=COMMIT,
        complete_files=8,total_download_bytes=sum(x[0]for x in ROWS.values()),maximum_object_bytes=2*1024**2,
        destination=approved+'references/gctb-2.05beta/tutorial-cc7fa7d7-v1/',
        software_installation=False,scientific_analysis=False,input_filtering=False,WSL_created_or_enabled=False)
    (out/'REFERENCE-PLAN.json').write_text(json.dumps(plan,indent=2)+'\n');print(json.dumps(plan),flush=True)
    rows={}
    for name,(size,git_sha)in ROWS.items():
        url='https://raw.githubusercontent.com/jianzeng/GCTB/'+COMMIT+'/'+name
        with urllib.request.urlopen(url,timeout=90)as response:data=response.read(size+1)
        assert len(data)==size and hashlib.sha1(b'blob '+str(size).encode()+b'\0'+data).hexdigest()==git_sha,'Original Git blob differs: '+name
        p=files/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
        rows[name]=dict(source_url=url,bytes=size,git_blob_sha1=git_sha,sha256=hashlib.sha256(data).hexdigest())
    fam=(files/'tutorial/data/1000G_eur_chr22.fam').read_text().splitlines()
    bim=(files/'tutorial/data/1000G_eur_chr22.bim').read_text().splitlines()
    bed=(files/'tutorial/data/1000G_eur_chr22.bed').read_bytes()
    assert bed[:3]==bytes.fromhex('6c1b01')and len(bed)==3+len(bim)*((len(fam)+3)//4),'Complete original SNP-major BED dimensions differ'
    lock=dict(schema_version=1,gcs_bundle_prefix=plan['destination'],files=rows,metadata=dict(
        source_repository='jianzeng/GCTB',commit=COMMIT,individuals=len(fam),SNPs=len(bim),all_original_rows_and_bytes_selected=True,
        original_tutorial_MAF_filter_applied=False,original_tutorial_simulation_executed=False,
        annotation_or_LD_matrices_generated=False,repository_license='MIT; no new dataset licence is inferred',
        scope='Public software-control source inputs, not author study cohorts or a biological validation',
        restore='gcloud storage cp URI#GENERATION NEW_PATH; verify complete declared SHA256/bytes before use. Never silently choose a new generation.'))
    lockpath=out/'REFERENCE-LOCK.json';lockpath.write_text(json.dumps(lock,indent=2)+'\n',encoding='utf8',newline='\n')
    spec=importlib.util.spec_from_file_location('gctb_reference_mirror',helper);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    receipt=module.mirror(files,lockpath,out/'REFERENCE-GCS.json',approved,plan['maximum_object_bytes'])
    print(json.dumps(dict(status=receipt['status'],complete_files=len(rows),individuals=len(fam),SNPs=len(bim),software_or_analysis_executed=False)),flush=True)
    return dict(lock=lock,receipt=receipt,plan=plan)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['out','mirror-helper']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--approved-prefix',required=True);a=p.parse_args();prepare(a.out.resolve(),a.mirror_helper.resolve(strict=True),a.approved_prefix)
