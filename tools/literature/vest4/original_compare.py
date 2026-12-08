"""Replay the packaged original VEST4 interface and compare all clinical outputs on the authorized host."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from original_reference_check import source, txs

def sha(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def run(jar, root, runtime, label, query, build, extra=(), expected=0):
    out=root/('packaged-'+label)
    cmd=['java','-jar',str(jar),'vest4','original','--input',str(query),'--out',str(out),
         '--build',build,'--runtime-dir',str(runtime),*extra]
    with (root/('packaged-'+label+'.log')).open('w') as log:
        code=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT).returncode
    if code!=expected:raise RuntimeError(f'{label}: expected {expected}, got {code}')
    return out

def table(path):
    with path.open(newline='') as stream:return list(csv.DictReader(stream,delimiter='\t'))

def check(root,label,out):
    refs=source(root/f'direct-{label}/result.sqlite')
    summary=json.loads((out/'source-summary.json').read_text())
    rows=table(out/'annotations.tsv');components=table(out/'transcripts.tsv')
    bytag={}
    for row in components:
        bytag.setdefault(row['id'],[]).append(row)
    nscore=0
    for row in rows:
        tag=row['id'];original=refs.get(tag)
        if not original:
            assert row['status']=='unmapped_or_rejected' and row['score']==''
            continue
        assert [row[k] for k in ('mapped_chrom','mapped_pos','mapped_ref','mapped_alt')]==[
           str(original[k]) for k in ('hg38chrom','hg38pos','hg38ref','hg38alt')]
        assert row['mapper_transcript']==(original['base__transcript'] or '')
        if original['vest__score'] is None:
            assert row['status']=='no_score' and row['score']==''
            continue
        nscore+=1
        assert row['status']=='scored' and float(row['score'])==original['vest__score']
        assert float(row['pval'])==original['vest__pval'] and row['score_transcript']==original['vest__transcript']
        assert row['bp4_benign']==(original['vest__bp4_benign'] or '') and row['pp3_pathogenic']==(original['vest__pp3_pathogenic'] or '')
        expected=txs(original);actual=bytag[tag]
        assert len(expected)==len(actual)
        first=max(range(len(expected)),key=lambda j:expected[j][1])
        for j,(ref,r) in enumerate(zip(expected,actual)):
            assert [r['transcript'],float(r['score']),float(r['pval']),r['bp4_benign'],r['pp3_pathogenic']]==ref
            assert r['selected']==str(j==first).lower()
    assert len(rows)==summary['input_alleles'] and sum(map(len,bytag.values()))==len(components)
    return dict(allele_rows=len(rows),scored=nscore,complete_transcript_records=len(components),
                row_states=summary['states'],all_mapped_alleles_and_fields_agree=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workspace',type=Path);p.add_argument('runtime',type=Path);p.add_argument('jar',type=Path)
    p.add_argument('--sha256',required=True);p.add_argument('--output-dir',type=Path,help='Optional new directory for a separate package replay');a=p.parse_args()
    root,runtime,jar=a.workspace.resolve(),a.runtime.resolve(),a.jar.resolve()
    dest=a.output_dir.resolve() if a.output_dir else root
    if a.output_dir:dest.mkdir(mode=0o700)
    assert sha(jar)==a.sha256
    report=dict(jar_sha256=a.sha256,direct_comparisons={},controls={})
    for label,build in [('P174','GRCh38'),('official','GRCh38'),('panel','GRCh38'),('P103','GRCh37')]:
        out=run(jar,dest,runtime,label,root/f'direct-{label}/input.vcf',build)
        report['direct_comparisons'][label]=check(root,label,out)
    controls=dest/'controls.tsv'
    controls.write_text('chrom\tpos\tref\talt\tid\n11\t67207624\tA\tG,T\tmulti\n11\t67207624\tA\tG\trepeat\n'
                        '11\t67207624\tC\tG\twrong_reference\n11\t67207624\tA\tAT\tinsertion\n11\t67207624\tA\tA\tsame\n')
    out=run(jar,dest,runtime,'controls',controls,'GRCh38')
    rs=table(out/'annotations.tsv')
    assert len(rs)==6 and rs[0]['score']==rs[2]['score'] and rs[0]['status']==rs[2]['status']=='scored'
    assert [r['alt_index'] for r in rs[:2]]==['1','2']
    assert [r['status'] for r in rs[-3:]]==['ref_mismatch','unsupported_allele','ref_equals_alt']
    assert 'WARNING.' in (out/'WARNINGS.md').read_text()
    report['controls']['mixed_inputs']=dict(Counter(r['status'] for r in rs))
    for label,options,expected in [('missing-data',['--modules-dir',str(root/'unavailable')],3),
                                   ('missing-python',['--python',str(root/'unavailable')],3),
                                   ('invalid-threads',['--threads','0'],2),('timeout',['--timeout-seconds','1'],2)]:
        out=run(jar,dest,runtime,label,controls,'hg38',options,expected)
        assert not (out/'annotations.tsv').exists() and (out/'WARNINGS.md').is_file()
        report['controls'][label]=dict(exit_code=expected,warnings=True,partial_score_table=False)
    report['status']='PASS'
    (dest/'ORIGINAL-COMPARISON.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    main()
