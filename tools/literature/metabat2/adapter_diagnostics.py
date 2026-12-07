#!/usr/bin/env python3
"""Validate the packaged MetaBAT 2.12.1 failure and zero-result paths with neutral local fixtures."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('jar','runtime','work','receipt'):
        parser.add_argument('--'+key,type=Path,required=True)
    parser.add_argument('--sha256',required=True)
    a=parser.parse_args()
    assert sha(a.jar)==a.sha256
    a.work.mkdir(parents=True,exist_ok=False)
    assembly=a.work/'neutral.fa'
    assembly.write_text('>neutralA\n'+'ACGT'*750+'\n>neutralB\n'+'CATG'*750+'\n')
    mismatch=a.work/'mismatch.fa'
    mismatch.write_text('>wrongName\n'+'ACGT'*750+'\n>neutralB\n'+'CATG'*750+'\n')
    header='@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:neutralA\tLN:3000\n@SQ\tSN:neutralB\tLN:3000\n'
    def samrow(n,ref,pos):
        return f'{n}\t0\t{ref}\t{pos}\t60\t40M\t*\t0\t0\t'+'ACGT'*10+'\t'+'I'*40+'\tNM:i:0\n'
    for name,data in [('valid',samrow('r1','neutralA',149)+samrow('r2','neutralA',253)),
                      ('unsorted',samrow('r2','neutralA',253)+samrow('r1','neutralA',149)),
                      ('empty','')]:
        sam=a.work/(name+'.sam')
        sam.write_text(header+data)
        subprocess.run(['samtools','view','-b','-o',str(a.work/(name+'.bam')),str(sam)],check=True)
        (a.work/(name+'.list')).write_text(name+'.bam\n')
    single=a.work/'single.sam'
    single.write_text('@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:one\tLN:1\nsingle\t0\tone\t1\t60\t1M\t*\t0\t0\tA\tI\tNM:i:0\n')
    subprocess.run(['samtools','view','-b','-o',str(a.work/'single.bam'),str(single)],check=True)
    (a.work/'single.list').write_text('single.bam\n')
    (a.work/'broken.list').write_text('absent.bam\n')
    noexec=a.work/'wrong/bin'
    noexec.mkdir(parents=True)
    (noexec/'metabat2').write_bytes(b'Wrong build, never execute.\n')
    (noexec/'metabat2').chmod(0o700)
    cases=[]
    def check(label,op,args,expected,warning=None,runtime=a.runtime):
        dest=a.work/label
        with (a.work/(label+'.console')).open('wb') as log:
            proc=subprocess.run(['java','-jar',str(a.jar),'metabat2',op,'--runtime-dir',str(runtime),'--out',str(dest),*map(str,args)],
                                stdout=log,stderr=subprocess.STDOUT,timeout=210)
        assert proc.returncode==expected, (label,proc.returncode,(a.work/(label+'.console')).read_text()[-1200:])
        state=json.loads((dest/'analysis-status.json').read_text())
        assert state['exit_code']==expected
        if warning: assert warning.lower() in (dest/'WARNINGS.md').read_text().lower(), label
        if expected:
            assert not any((dest/n).exists() for n in ('bins','depth.tsv','bin-contigs.tsv','bin-summary.tsv'))
        result={'case':label,'operation':op,'expected_exit':expected,'actual_exit':proc.returncode,'status':state['status'],'warning_checked':warning}
        cases.append(result)
        return dest,result
    check('missing-runtime','bin-original',['--assembly',assembly],3,'SKIP3',a.work/'absent-runtime')
    check('wrong-release','bin-original',['--assembly',assembly],3,'authenticated',noexec.parent)
    check('missing-bam','depth-original',['--bams',a.work/'broken.list'],3,'BAM')
    check('bad-threshold','bin-original',['--assembly',assembly,'--min-contig',1499],2,'min-contig')
    check('wrong-reference','depth-original',['--assembly',mismatch,'--bams',a.work/'valid.list'],2,'reference identifiers')
    failed,result=check('genuine-unsorted-bam','depth-original',['--assembly',assembly,'--bams',a.work/'unsorted.list'],2,'exited')
    assert 'not sorted' in (failed/'runtime.log').read_text()
    result['original_sort_diagnostic']=True
    valid,case=check('real-jgi-depth','depth-original',['--bams',a.work/'valid.list','--assembly',assembly,'--percent-identity',97],0)
    rows=(valid/'depth.tsv').read_text().splitlines()
    assert len(rows)==3 and rows[1].split('\t')[2]!='0'
    case['data_rows']=2
    empty,case=check('genuine-zero-depth','depth-original',['--bams',a.work/'empty.list','--no-variance','true'],0,'no positive')
    rows=(empty/'depth.tsv').read_text().splitlines()
    assert all(float(row.split('\t')[2])==0 for row in rows[1:]) and len(rows[0].split('\t'))==4
    case['all_reported_depths_zero']=True
    single,case=check('genuine-undefined-variance','depth-original',['--bams',a.work/'single.list','--include-edge-bases','true'],0,'undefined sample variance')
    fields=(single/'depth.tsv').read_text().splitlines()[1].split('\t')
    assert float(fields[2])==1 and fields[-1].lower() in ('nan','-nan','+nan')
    case['original_variance_token']=fields[-1]
    check('variance-free-bin-input','bin-original',['--assembly',assembly,'--depth',empty/'depth.tsv'],2,'mean/variance')
    binned,case=check('genuine-zero-bins','bin-original',['--assembly',assembly,'--min-contig',1500,'--min-bin-size',100000,
                           '--threads',1,'--seed',42,'--unbinned','true'],0,'zero bins')
    assert '0 bins (0 bases in total) formed.' in (binned/'runtime.log').read_text()
    assert len((binned/'bin-summary.tsv').read_text().splitlines())==1
    case['original_saved_membership_present']=(binned/'bins/bin').is_file()
    case['emitted_bins']=0
    receipt={'status':'PASS','producer_sha256':a.sha256,'release':'2.12.1','source_commit':'37db58fe3fda88f118dfdf18899d953eeac8e852',
             'fixture_scope':'Neutral synthetic alignment and composition controls, independent of the six environmental original comparisons.',
             'cases':cases,'count':len(cases)}
    a.receipt.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({'status':'PASS','cases':len(cases)}))


if __name__=='__main__':
    main()
