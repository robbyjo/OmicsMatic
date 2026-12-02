"""Mirror only enumerated public tutorial-derived references; never runtime payloads."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

sys.dont_write_bytecode=True


def mirror(root,helper,out,approved):
    assert approved=='gs://fhs-data/joehanes/omicsmatic/'and not out.exists()
    names=['control-inputs-v2/tutorial/data/'+n for n in ['sim.phen','sim.ma','causal_anno.txt']]
    names+=['summary-imputation-v1/imputed.imputed.ma']
    names+=['ld-preparation-v1/sparse/reference.ldm.sparse'+s for s in ['.info','.bin']]
    ld=root/'ld-preparation-v2/ldm'
    ldnames=sorted(p.name for p in ld.iterdir())
    assert len(ldnames)==54 and set(ldnames)=={'snp.info','ldm.info'}|{f'block{i}{suffix}'for i in range(1563,1589)for suffix in ['.ldm.bin','.eigen.bin']}
    names+=['ld-preparation-v2/ldm/'+n for n in ldnames]
    assert len(names)==60 and not any('library/'in n or'/bin/gctb'in n for n in names)
    rows={}
    for name in names:
        p=root/name;assert p.is_file()and not p.is_symlink()and p.resolve().is_relative_to(root)
        with p.open('rb')as f:rows[name]=dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest(),source_url=
            'https://github.com/jianzeng/GCTB/blob/cc7fa7d765c83a89c6375946cf77fe50ba1a317e/tutorial/GCTB_tutorial.Rmd'if name.startswith('control-inputs-')else'https://gctbhub.cloud.edu.au/software/gctb/download/gctb_2.05beta_scr.zip')
    assert sum(v['bytes']for v in rows.values())<256*1024**2
    out.mkdir(mode=0o700)
    lock=dict(schema_version=1,gcs_bundle_prefix=approved+'references/gctb-2.05beta/derived-tutorial-cc7fa7d7-v1/',files=rows,
        metadata=dict(original_repository='jianzeng/GCTB',commit='cc7fa7d765c83a89c6375946cf77fe50ba1a317e',original_subjects=378,original_reference_snps=15938,source_MAF_selected_summary_snps=15878,original_imputed_missing_snps=60,
        original_tutorial_seed=555,model_control_seed=20261202,ld_blocks=26,manual_subsampling_or_repair=False,installed_runtime_payloads_exported=False,
        derivation='Unchanged original tutorial R simulation/GWAS/annotation chunks with private BEDMatrix2.0.4/crochet2.3.0 on R4.6.2; exact unmodified original GCTB2.05beta sparse/block/eigen and explicit summary-imputation operations. See TUTORIAL-PREPARED-INPUTS, TUTORIAL-LD-PREPARED and ORIGINAL-CONTROL-ATTEMPTS in repository.',
        scope='Public synthetic software-control reference inputs and LD, not user study data, installed libraries, binary executables, model-fit traces or biological validation. Each source_url names the derivation source, not a direct payload download; restore payloads from the exact GCS generations.',
        restore='gcloud storage cp URI#GENERATION NEW_PATH; preserve the relative paths in files and verify each complete declared SHA256/size before use. No automatic generation upgrade. Restore the eight original source references from TUTORIAL-REFERENCE-GCS separately.'))
    lockpath=out/'REFERENCE-LOCK.json';lockpath.write_text(json.dumps(lock,indent=2)+'\n',encoding='utf8')
    print(json.dumps(dict(operation='Create-only exact-generation full readback of enumerated public derived references only',files=len(rows),bytes=sum(v['bytes']for v in rows.values()),destination=lock['gcs_bundle_prefix'],installed_runtime_payloads_exported=False)),flush=True)
    spec=importlib.util.spec_from_file_location('gctb_reference_mirror',helper);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    receipt=module.mirror(root,lockpath,out/'REFERENCE-GCS.json',approved,128*1024**2)
    print(json.dumps(dict(status=receipt['status'],complete_files=len(rows))),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['root','mirror-helper','out']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--approved-prefix',required=True);a=p.parse_args();mirror(a.root.resolve(strict=True),a.mirror_helper.resolve(strict=True),a.out.resolve(),a.approved_prefix)
