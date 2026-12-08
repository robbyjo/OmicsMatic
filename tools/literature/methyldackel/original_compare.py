"""Compare the released original MethylDackel command with 21 independent public human source runs."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
    root=Path(sys.argv[1]).resolve();jar=Path(sys.argv[2]).resolve();expected_sha=sys.argv[3]
    assert sha(jar)==expected_sha
    dest=root/('packaged-'+expected_sha[:12]);dest.mkdir(mode=0o700)
    source=json.loads((root/'ORIGINAL-DIRECT.json').read_text());sources=source['profiles']
    cases=[]
    for chrom in ('chr1','chr21'):
        common=['--reference',str(root/f'human/{chrom}.fa'),'--bam',str(root/f'human/{chrom}.bam')]
        for suffix,op,extra in [('default','extract',[]),('all','extract',['--contexts','CpG,CHG,CHH']),
            ('integrated-merge','extract',['--contexts','CpG,CHG,CHH','--merge-context','true']),
            ('mbias','mbias',[]),('per-read','per-read',[])]:
            cases.append((chrom+'-'+suffix,op,common+extra))
        for context in ('CpG','CHG','CHH'):
            cases.append((chrom+'-merge-'+context,'merge-context',['--reference',str(root/f'human/{chrom}.fa'),
                '--calls',str(root/f'direct/{chrom}-all/calls_{context}.bedGraph')]))
    common=['--reference',str(root/'human/chr1.fa'),'--bam',str(root/'human/chr1.bam')];bed=str(root/'human/regions.bed')
    cases.extend([('chr1-restricted','extract',common+['--min-mapq','20','--min-baseq','15','--min-depth','2','--threads','2','--contexts','CpG,CHG,CHH','--regions',bed]),
        ('chr1-keep','extract',common+['--keep-duplicates','true','--keep-singletons','true','--keep-discordant','true','--ot','5,0,0,0','--region','chr1:10001-45000']),
        ('chr1-methylkit','extract',common+['--format','methylkit','--contexts','CpG,CHG,CHH']),
        ('chr1-bias-filtered','mbias',common+['--no-svg','true','--contexts','CpG,CHG,CHH','--min-mapq','15','--regions',bed]),
        ('chr1-read-filtered','per-read',common+['--regions',bed,'--min-mapq','20','--min-baseq','15','--ignore-flags','0xD00'])])
    def run(case,op,options,expected=0):
        out=dest/case
        with (dest/(case+'.log')).open('w') as log:
            res=subprocess.run(['java','-jar',str(jar),'methyldackel','original-'+op,*options,'--out',str(out)],stdout=log,stderr=subprocess.STDOUT)
        if res.returncode!=expected:raise RuntimeError(f'{case}: expected {expected}, got {res.returncode}. See private case log.')
        return out
    report={'jar_sha256':expected_sha,'profiles':{},'diagnostics':{}}
    for case,op,options in cases:
        out=run(case,op,options)
        observed={}
        for filename,control in sources[case].items():
            f=out/filename
            if sha(f)!=control['sha256']:raise ValueError(case+' mismatched '+filename)
            observed[filename]=dict(bytes=f.stat().st_size,sha256=sha(f))
        report['profiles'][case]=observed
    ctrl=dest/'controls';ctrl.mkdir()
    (ctrl/'partial.bg').write_text('chr1\t28511\t28512\t100\t1\t0\nabsent\t0\t1\t0\t0\t1\n')
    # The true original exits 0 on an unknown contig and retains part of its output.
    orig=Path.home()/'.local/opt/omicsmatic/methyldackel/0.5.2/bin/MethylDackel'
    bad=subprocess.run([str(orig),'mergeContext','-o',str(ctrl/'partial-result.bg'),str(root/'human/chr1.fa'),str(ctrl/'partial.bg')],capture_output=True,text=True)
    assert bad.returncode==0 and 'unknown chromosome name' in bad.stderr
    report['diagnostics']['source_exit_zero_on_unknown_contig']={'exit':bad.returncode,'nonheader_output_rows':sum(not l.startswith('track') for l in (ctrl/'partial-result.bg').open())}
    shutil.copyfile(root/'human/chr1.bam',ctrl/'unindexed.bam')
    for label,op,opts,code in [
        ('missing-executable','extract',common+['--executable',str(ctrl/'no-runtime')],3),
        ('missing-bai','extract',['--reference',common[1],'--bam',str(ctrl/'unindexed.bam')],3),
        ('unknown-contig','merge-context',['--reference',common[1],'--calls',str(ctrl/'partial.bg')],2),
        ('bad-coverage','extract',common+['--min-depth','0'],2),
        ('bad-interval','extract',common+['--region','chr1:1-999999999'],2)]:
        out=run(label,op,opts,code);assert (out/'WARNINGS.md').is_file() and not list(out.glob('*.bedGraph'))
        report['diagnostics'][label]={'exit':code,'actionable_warning':True,'no_partial_calls':True}
    out=run('zero-coverage','extract',common+['--min-mapq','255'])
    assert (out/'WARNINGS.md').is_file() and len((out/'calls_CpG.bedGraph').read_text().splitlines())==1
    report['diagnostics']['zero-coverage']={'exit':0,'prominent_warning':True,'data_rows':0}
    assert 'decimal 3328' in (dest/'chr1-read-filtered/WARNINGS.md').read_text()
    test=root/'direct/upstream-tests'
    flag_bam=ctrl/'flags.coordinate.bam'
    subprocess.run(['samtools','sort','-o',str(flag_bam),str(test/'cg_aln.bam')],check=True)
    subprocess.run(['samtools','index',str(flag_bam)],check=True)
    flagcase=['--reference',str(test/'cg100.fa'),'--bam',str(flag_bam),'--min-mapq','2']
    for mask in ('0xD00','3328'):
        out=run('flags-'+mask,'extract',flagcase+['--require-flags',mask])
        count=len((out/'calls_CpG.bedGraph').read_text().splitlines())-1
        expected=48 if mask=='0xD00' else 0
        assert count==expected and (out/'WARNINGS.md').is_file()
        report['diagnostics']['require-flags-'+mask]={'original_effective_decimal':0 if mask=='0xD00' else 3328,'called_sites':count,'prominent_warning':True}
    report['status']='PASS'
    (root/'ORIGINAL-COMPARISON.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print('All original products agree:',len(cases),sum(len(x) for x in report['profiles'].values()))

if __name__=='__main__':main()
