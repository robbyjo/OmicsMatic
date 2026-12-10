"""Compare the verified pooled Jurkat calls to the P023 reference-SNP fraction with a K562 positive control."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def compare(rpe,jurkat,out):
    work=jurkat/'whole-jurkat';source=work/'verify.json';proof=json.loads(source.read_bytes())
    k562=json.loads((rpe/'STUDY-LDSC-K562.json').read_bytes())['results']['K562']
    if proof.get('status')!='PASS' or not proof.get('original_and_packaged_files_byte_identical'):
        raise ValueError('Complete and verify the pooled Jurkat original/packaged comparison first.')
    if k562['counts']['common']!=5961159 or k562['counts']['common_in']!=198029 or not k562['agreement_at_published_precision']:
        raise ValueError('Restore and verify the eligible K562 positive control before proceeding.')
    p=work/'direct/run_accessible_regions.narrowPeak';sha=digest(p)
    if proof['output_sha256'].get(p.name)!=sha:raise ValueError('Jurkat peak file changed after verification.')
    with p.open('rb') as f:records=sum(1 for line in f if line.strip() and not line.startswith((b'track',b'browser',b'#')))
    if records!=proof['accessible_peaks']:raise ValueError('Jurkat peak count differs from its verified source.')
    if not records:
        report=dict(status='SKIPPED',scope='No eligible accessible intervals',warning='The original pooled Jurkat call succeeded with zero peaks. A peak-annotation fraction comparison is skipped. Check both pooled BAMs, original log and upstream warnings before interpretation.')
    else:
        child=out.with_suffix('.comparison.pending');cmd=[sys.executable,str(Path(__file__).with_name('study_ldsc_overlap.py')),'compare','--universe',str(rpe/'ldsc-universe'),
             '--annotation','K562='+str(rpe/'ldsc-reference/K562_ATAC_ENCODE_forUse.hg19.bed'),'--annotation','Jurkat='+str(p),'--out',str(child)]
        subprocess.run(cmd,check=True)
        report=json.loads(child.read_bytes())
        if report['results']['K562']['counts']!=k562['counts']:raise ValueError('The positive reference changed during the Jurkat comparison.')
        child.unlink()
    report.update(jurkat_verifier_sha256=digest(source),jurkat_peaks_sha256=sha,verified_jurkat_peak_rows=records,k562_verified=True)
    temp=out.with_suffix('.pending');temp.write_text(json.dumps(report,indent=2)+'\n');temp.replace(out)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('rpe','jurkat','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();compare(a.rpe.resolve(),a.jurkat.resolve(),a.out.resolve())
