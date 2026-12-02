"""Separate permitted private BEDMatrix setup and unchanged full tutorial input generation.

This prepares public software controls, not author study results. The GCTB
analysis adapter must never install these control-only R dependencies.
"""
import argparse
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import urllib.request

SNAPSHOT='https://packagemanager.posit.co/cran/2026-12-01'
VERSIONS={'crochet':'2.3.0','BEDMatrix':'2.0.4'}


def require(value,message):
    if not value:raise ValueError(message)


def pin(path):
    with path.open('rb')as stream:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def download(url,path,maximum):
    require(not path.exists(),'NEW download required')
    with urllib.request.urlopen(url,timeout=90)as response,path.open('xb')as stream:
        size=0
        while raw:=response.read(1024**2):
            size+=len(raw);require(size<=maximum,'Complete download capacity exceeded');stream.write(raw)
    return dict(source_url=url,**pin(path))


def prepare(reference,setup,out,allow,reuse=False):
    require(allow or reuse,'Explicit --allow-install required for separate control-only dependencies')
    require(reference.is_dir()and not out.exists()and ((not setup.exists()and not reuse)or(reuse and(setup/'DEPENDENCIES.json').is_file())),'Complete source, NEW control path and explicit valid dependency mode required')
    require(setup.parent.is_dir()and out.parent.is_dir(),'Existing private parents required')
    require(os.uname().machine=='x86_64'and shutil.which('Rscript')and shutil.which('g++'),'Existing allowed native Linux R/compiler required')
    require(shutil.disk_usage(out.parent).free>2*1024**3,'Whole control preparation needs at least2GiB free')
    lock=json.loads((reference/'REFERENCE-LOCK.json').read_bytes())
    require(lock['metadata']['individuals']==378 and lock['metadata']['SNPs']==15938,'Complete original tutorial population required')
    for name,row in lock['files'].items():require(pin(reference/'files'/name)=={k:row[k]for k in ['bytes','sha256']},'Complete source changed: '+name)
    if not reuse:
        setup.mkdir(mode=0o700)
        for name in ['library','cache','tmp','logs']:(setup/name).mkdir()
    plan=dict(operation='Separate private control-only dependency setup, then four unchanged original tutorial chunks',
        snapshot=SNAPSHOT,packages=VERSIONS,library=str(setup/'library'),input_individuals=378,input_SNPs=15938,
        shared_libraries_modified=False,GCTB_model_execution=False,WSL_created_or_enabled=False,
        original_tutorial_MAF_selection='Original code MAF>=0.01, no extra filter/subsample',
        original_tutorial_simulation='Original set.seed(555), h2=0.5,10 causal variants,S=-1',
        maximum_source_archive_bytes=64*1024**2,installation_parallelism=1,BLAS_OMP_threads=1)
    if not reuse:(setup/'PLAN.json').write_text(json.dumps(plan,indent=2)+'\n')
    print('CONTROL_SETUP_PLAN',json.dumps(dict(plan,reuse_existing_private_dependencies=reuse)),flush=True)
    env=dict(PATH='/usr/bin:/bin',HOME=str(Path.home()),R_LIBS_USER=str(setup/'library'),TMPDIR=str(setup/'tmp'),
             LC_ALL='C',LANG='C',TZ='UTC',MAKEFLAGS='-j1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    downloads=json.loads((setup/'DEPENDENCIES.json').read_bytes())['downloads']if reuse else{}
    for package,version in VERSIONS.items():
        if reuse:
            require(downloads[package]['source_url']==SNAPSHOT+'/src/contrib/'+package+'_'+version+'.tar.gz','Exact existing dependency source differs')
            continue
        archive=setup/'cache'/(package+'_'+version+'.tar.gz')
        downloads[package]=download(SNAPSHOT+'/src/contrib/'+archive.name,archive,plan['maximum_source_archive_bytes'])
        with tarfile.open(archive)as source:
            description=source.extractfile(package+'/DESCRIPTION').read().decode()
            require(re.search(r'^Version:\s*'+re.escape(version)+r'\s*$',description,re.M),'Pinned package edition differs')
            license_=re.search(r'^License:\s*(.*)$',description,re.M).group(1)
            require(license_.startswith('MIT'),'Inspect unexpected control dependency terms before installing')
            downloads[package]['declared_license']=license_
        args=['nice','-n','15','/usr/bin/R','CMD','INSTALL','--library='+str(setup/'library'),str(archive)]
        with (setup/'logs'/(package+'.stdout')).open('xb')as stdout,(setup/'logs'/(package+'.stderr')).open('xb')as stderr:
            p=subprocess.run(args,env=env,stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr,timeout=600)
        require(p.returncode==0,'Private control package failed: '+package+'; read original setup logs, no model result admitted')
        print('PRIVATE_CONTROL_PACKAGE_INSTALLED',package,version,flush=True)
    probe=subprocess.run(['/usr/bin/Rscript','--vanilla','-e',
        'cat("R:",as.character(getRversion()),"\\n",sep="");for(p in c("crochet","BEDMatrix")){library(p,character.only=TRUE);cat(p,as.character(packageVersion(p)),find.package(p),"\\n")}'],
        env=env,capture_output=True,text=True,timeout=60)
    require(probe.returncode==0 and probe.stdout.startswith('R:4.6.2\n') and str(setup/'library')in probe.stdout,'Original R4.6.2/control dependency namespace probe failed')
    for package,version in VERSIONS.items():require(package+' '+version+' '+str(setup/'library'/package)in probe.stdout,'Effective original dependency path/version differs')
    if not reuse:
        (setup/'DEPENDENCIES.json').write_text(json.dumps(dict(downloads=downloads,probe=dict(exit=probe.returncode,stdout=probe.stdout,stderr=probe.stderr),
            private_control_only=True,installed_runtime_payload_exported=False,scientific_model_executed=False),indent=2)+'\n')
        # Retire verified installation downloads immediately; the exact source URLs/hashes and private library remain.
        free=shutil.disk_usage(setup).free;retired=[]
        for package,row in downloads.items():
            p=setup/'cache'/(package+'_'+VERSIONS[package]+'.tar.gz');require(pin(p)=={k:row[k]for k in ['bytes','sha256']},'Setup cache changed')
            p.unlink();retired.append(dict(path=str(p),bytes=row['bytes'],sha256=row['sha256']))
        (setup/'CACHE-CLEANUP.json').write_text(json.dumps(dict(removed=retired,free_bytes_before=free,free_bytes_after=shutil.disk_usage(setup).free,
            no_process_stopped=True,required_private_library_retained=True,source_recovery=downloads),indent=2)+'\n')
    def library_inventory():
        values={}
        for p in (setup/'library').rglob('*'):
            require(not p.is_symlink(),'Unexpected private control dependency link')
            if p.is_file():values[str(p.relative_to(setup/'library'))]=pin(p)
        return values
    inventory=library_inventory();binding=setup/'CONTROL-R-PRIVATE-LIBRARY.json'
    if binding.exists():require(json.loads(binding.read_bytes())==inventory,'Private control dependency changed; do not refresh a saved binding')
    else:binding.write_text(json.dumps(inventory,indent=2)+'\n')
    out.mkdir(mode=0o700);(out/'tutorial').mkdir();data=out/'tutorial/data';data.mkdir();(out/'tutorial/results').mkdir()
    for name in ['1000G_eur_chr22.bed','1000G_eur_chr22.bim','1000G_eur_chr22.fam','1000G_eur_chr22.freq','ref_b37_1588blocks.pos']:
        shutil.copyfile(reference/'files/tutorial/data'/name,data/name)
    rmd=reference/'files/tutorial/GCTB_tutorial.Rmd'
    chunks=re.findall(r'```\{r[^}]*\}\s*\n(.*?)\n```',rmd.read_text(),re.S)
    selected=[]
    for marker in ['bed_file <- file.path(data_dir','set.seed(555)','gwas_sumstats <- data.frame(','anno_data <- data.frame(']:
        matches=[c for c in chunks if marker in c];require(len(matches)==1,'Exactly one original complete preparation chunk required: '+marker);selected.append(matches[0])
    prefix='' # Honor the first unchanged source chunk's original tutorial/data/results cwd layout.
    suffix='''
stopifnot(n_ind==378,n_snp_all==15938,nrow(geno)==378,length(y)==378,all(is.finite(y)))
write.table(data.frame(original_index=seq_len(n_snp_all),SNP=bim_all$SNP,source_MAF=maf_all,selected_by_original_tutorial=keep_snp),file.path(result_dir,"SOURCE-SNP-SELECTION.tsv"),quote=FALSE,sep="\\t",row.names=FALSE)
write.table(data.frame(item=c("original_individuals","original_SNPs","source_MAF_retained_SNPs","source_MAF_excluded_SNPs","nonfinite_phenotypes","causal_variants"),value=c(n_ind,n_snp_all,n_snp,n_snp_all-n_snp,sum(!is.finite(y)),length(causal_idx))),file.path(result_dir,"POPULATIONS.tsv"),quote=FALSE,sep="\\t",row.names=FALSE)
'''
    script=out/'prepare.R';script.write_text(prefix+'\n'.join(selected)+suffix,encoding='utf8',newline='\n')
    argv=['nice','-n','15','/usr/bin/Rscript','--vanilla',str(script)]
    with (out/'original.stdout').open('xb')as stdout,(out/'original.stderr').open('xb')as stderr:
        p=subprocess.run(argv,cwd=out/'tutorial',env=env,stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr,timeout=1200)
    require(p.returncode==0,'Original full tutorial preparation failed; preserve logs and do not repair/subsample inputs')
    require(library_inventory()==inventory,'Private control dependency changed during preparation')
    result=dict(status='COMPLETE_FOUR_UNCHANGED_ORIGINAL_TUTORIAL_PREPARATION_CHUNKS_ONLY',recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        reference_lock=pin(reference/'REFERENCE-LOCK.json'),tutorial_Rmd=pin(rmd),script=pin(script),
        original_chunks=[dict(bytes=len(c.encode()),sha256=hashlib.sha256(c.encode()).hexdigest())for c in selected],
        argv=argv,cwd=str(out/'tutorial'),private_dependency_binding=pin(binding),R='4.6.2',control_only_package_versions=VERSIONS,
        populations=(out/'tutorial/results/POPULATIONS.tsv').read_text(),
        files={str(p.relative_to(out)):pin(p)for p in out.rglob('*')if p.is_file()},
        manual_identifier_or_value_repair=False,manual_subsampling=False,upstream_model_executed=False,
        GCTB_R_RC_S_analysis_qualified=False,new_family_credit=0,whole_goal_complete=False)
    (out/'PREPARED-INPUTS.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8',newline='\n')
    print('PREPARED_FULL_TUTORIAL_INPUTS',json.dumps({k:result[k]for k in ['status','populations','upstream_model_executed']}),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['reference','setup','out']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--allow-install',action='store_true');p.add_argument('--reuse-dependencies',action='store_true');a=p.parse_args()
    prepare(a.reference.resolve(),a.setup.resolve(),a.out.resolve(),a.allow_install,a.reuse_dependencies)
