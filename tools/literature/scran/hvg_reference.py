"""Compare all three exact scran source functions with unchanged installed R.

No package installation, namespace modification, variance fitting or cohort
analysis is performed. Base data.frames exercise the original table selection
path. SummarizedExperiment dispatch and S4 DataFrame execution remain separate.
"""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import urllib.error
import urllib.request

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/literature'))
from scran_release_source_audit import PACKAGES


def identity(raw):
    return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rscript',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--allow-download',action='store_true',required=True)
    a=p.parse_args()
    if not a.rscript.is_absolute() or not a.rscript.is_file():
        raise FileNotFoundError('Provide the existing permitted Rscript executable; skip dependent analysis if unavailable')
    if not a.out.is_absolute() or a.out.exists():
        raise ValueError('Require a NEW absolute output directory')
    a.out.mkdir()
    env=dict(os.environ,LC_ALL='C',LANG='C',LANGUAGE='C',R_ENVIRON_USER=os.devnull,R_PROFILE_USER=os.devnull)
    generator=ROOT/'tools/literature/scran/OriginalHvgSelection.R'
    versions=[]
    try:
        for edition,(release,size,sha) in PACKAGES.items():
            url=f'https://bioconductor.org/packages/{release}/bioc/src/contrib/scran_{edition}.tar.gz'
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'OmicsMatic-source-review'}),timeout=45) as response:
                raw=response.read(size+1)
            if identity(raw)!=dict(bytes=size,sha256=sha):
                raise ValueError('Complete original archive differs: '+edition)
            with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as archive:
                member=archive.getmember('scran/R/getTopHVGs.R')
                if not member.isfile() or member.size>100000:
                    raise ValueError('Expected regular complete original source member')
                original=archive.extractfile(member).read()
            source=a.out/f'getTopHVGs-{edition}.R'
            source.write_bytes(original)
            binary=a.out/f'original-{edition}.bin'
            argv=[str(a.rscript),'--vanilla',str(generator),str(source),str(binary)]
            with (a.out/f'{edition}.stdout').open('xb') as stdout, (a.out/f'{edition}.stderr').open('xb') as stderr:
                result=subprocess.run(argv,env=env,stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr,timeout=180)
            log=(a.out/f'{edition}.stdout').read_text()
            if result.returncode or (a.out/f'{edition}.stderr').stat().st_size:
                raise RuntimeError('Original R execution failed or emitted diagnostics; inspect '+edition+' stdout/stderr')
            counts={key:int(re.search(label+r' (\d+)',log)[1]) for key,label in [
                ('cases','ORIGINAL_SCRAN_HVG_COMPLETE_CASES'),('input_rows','ORIGINAL_SCRAN_HVG_COMPLETE_INPUT_ROWS'),
                ('selected_rows','ORIGINAL_SCRAN_HVG_SELECTED_ROWS')]}
            versions.append(dict(edition=edition,archive_url=url,archive=identity(raw),
                original_member=identity(original),reference=identity(binary.read_bytes()),
                argv=argv,exit_code=result.returncode,counts=counts))
        if len({x['reference']['sha256'] for x in versions})!=1:
            raise ValueError('Original editions do not produce identical complete selections; preserve each result')
        version=subprocess.check_output([str(a.rscript),'--vanilla','-e','cat(R.version.string)'],env=env,text=True)
        report=dict(schema_version=1,status='PASS_THREE_UNCHANGED_ORIGINAL_SCRAN_HVG_REFERENCE_POPULATIONS',
            versions=versions,r_version=version,rscript=identity(a.rscript.read_bytes()),
            generator=identity(generator.read_bytes()),reference_utility=identity(Path(__file__).read_bytes()),
            table_input='base data.frame; full original getTopHVGs function, with explicit row.names=FALSE and TRUE',
            original_source_patched=False,scran_package_installed=False,source_archives_cached=False,
            S4_DataFrame_execution_qualified=False,SummarizedExperiment_dispatch_qualified=False,
            modelGeneVar_implemented=False,whole_scran_family_qualified=False,catalog_credit=0,whole_goal_complete=False)
        (a.out/'REFERENCE.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8',newline='\n')
        print(json.dumps(dict(status=report['status'],editions=[x['edition'] for x in versions],counts=versions[0]['counts'])))
    except BaseException as error:
        (a.out/'FAILURE.json').write_text(json.dumps(dict(cause=str(error),required_action='Inspect raw diagnostics; preserve this attempt. Diagnose before a NEW directory. No automatic input repair or version substitution.'))+'\n')
        raise


if __name__=='__main__':
    try:
        main()
    except Exception as error:
        missing=isinstance(error,(FileNotFoundError,PermissionError,urllib.error.URLError))
        print(('SKIP3' if missing else 'FAIL2')+': '+str(error)+'; no scran family/catalog admission',file=sys.stderr)
        sys.exit(3 if missing else 2)
