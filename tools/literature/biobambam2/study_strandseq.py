from itertools import zip_longest
from pathlib import Path
from collections import Counter
import argparse,json,hashlib,subprocess
def sha(p,name='sha256'):
    with p.open('rb') as f:return hashlib.file_digest(f,name).hexdigest()
def records(p):
    with subprocess.Popen(['samtools','view',p],stdout=subprocess.PIPE) as proc:
        for row in proc.stdout:
            v=row.rstrip(b'\n').split(b'\t');yield v[:11],dict((x[:2],x[3:]) for x in v[11:])
        if proc.wait():raise RuntimeError(p)
def compare(src,direct,package):
    sizes=Counter();flags=Counter()
    for orig,rep,wr in zip_longest(records(src),records(direct),records(package)):
        assert orig is not None and rep is not None and wr is not None
        v,t=orig;u,aux=rep;z,tags=wr
        f,d,p=map(int,[v[1],u[1],z[1]])
        assert v[0]==u[0] and v[2:]==u[2:] and f&~1024==d&~1024 and u==z and aux==tags
        sizes['records']+=1;sizes['other_archived_auxiliary_differences']+=int(t!=aux)
        flags[('marked' if f&1024 else 'clear')+'_in_archive__'+('marked' if d&1024 else 'clear')+'_in_replay']+=1
        if int(v[4])>=10:
            sizes['MAPQ10_nonduplicate_in_archive_all_alignments']+=int(not f&1024)
            sizes['MAPQ10_nonduplicate_in_replay_all_alignments']+=int(not d&1024)
        if not f&0x900:
            sizes['primary_records']+=1
            if not f&4 and int(v[4])>=10:
                sizes['MAPQ10_primary_mapped_nonduplicate_in_archive']+=int(not f&1024)
                sizes['MAPQ10_primary_mapped_nonduplicate_in_replay']+=int(not d&1024)
    return dict(records=dict(sizes),duplicate_flags=dict(flags),package_standard_or_auxiliary_mismatches=0)
def main():
    parser=argparse.ArgumentParser()
    for s in ['source','bin-dir','jar','out']:parser.add_argument('--'+s,type=Path,required=True)
    parser.add_argument('--jar-sha',required=True);parser.add_argument('--index',action='store_true')
    a=parser.parse_args();out=a.out.resolve();out.mkdir();src=a.source.resolve()
    assert src.name=='ERR9995653.bam' and src.stat().st_size==79267778 and sha(src,'md5')=='86264c740ee67b3dd1c851ad719a9f37' and sha(a.jar)==a.jar_sha
    pg=[l for l in subprocess.check_output(['samtools','view','-H','--no-PG',src],text=True).splitlines() if l.startswith('@PG') and 'PN:bammarkduplicates' in l]
    assert len(pg)==1 and all(v in pg[0] for v in ['VN:2.0.76','markthreads=2','index=1','rmdup=0'])
    unmarked=out/'cleared.bam';direct=out/'direct.bam';metrics=out/'direct-metrics.txt';pkg=out/'packaged'
    subprocess.run(['samtools','view','--no-PG','--remove-flags','DUP','-bh','-o',unmarked,src],check=True)
    assert subprocess.check_output(['samtools','view','-c','-f','1024',unmarked]).strip()==b'0'
    argv=[a.bin_dir/'bammarkduplicates','markthreads=2','I='+str(unmarked),'O='+str(direct),'index=1','rmdup=0','M='+str(metrics),'tmpfile='+str(out/'direct.tmp')]
    with (out/'direct.log').open('wb') as f:subprocess.run(argv,stdout=f,stderr=f,check=True)
    argv=['java','-jar',a.jar,'biobambam2','mark-original','--version','2.0.76','--engine','bammarkduplicates','--threads','2','--bin-dir',a.bin_dir,'--bam',unmarked,'--out',pkg]
    if a.index:argv.append('--index')
    with (out/'packaged.log').open('wb') as f:subprocess.run(argv,stdout=f,stderr=f,check=True)
    result=compare(src,direct,pkg/'reads.bam')
    def comparable(p):
        t=p.read_text();return t[t.index('##METRICS'):].strip().splitlines()
    lines=comparable(metrics);assert lines==comparable(pkg/'metrics.txt')
    result.update(status='PASS',run='ERR9995653',sample='SAMEA110421559',source_study='Public C11 single-cell Strand-seq reference 10.1038/s41587-022-01551-4',source_project='PRJEB55012',P082_patient_replay=False,original_version='2.0.76',archived_program=pg[0],equal_metrics_and_histogram_lines=len(lines),jar_sha256=a.jar_sha,source_BAM_sha256=sha(src),source_BAM_bytes=src.stat().st_size,source_BAM_md5=sha(src,'md5'),requested_packaged_index=a.index)
    if a.index:
        archived_index=Path(str(src)+'.bai')
        if not archived_index.exists():subprocess.run(['samtools','index',src],check=True)
        name_set={s.split('\t')[0] for s in subprocess.check_output(['samtools','idxstats',src],text=True).splitlines()}
        prefix='chr' if 'chr1' in name_set else ''
        intervals=[prefix+'1:1000000-5000000',prefix+'7:10000000-15000000',prefix+'X:10000000-20000000']
        def indexed(path,region):
            h=hashlib.sha256();n=0
            with subprocess.Popen(['samtools','view',path,region],stdout=subprocess.PIPE) as proc:
                for row in proc.stdout:
                    fields=row.rstrip(b'\n').split(b'\t')
                    h.update(b'\t'.join(fields[:11]+sorted(fields[11:]))+b'\n');n+=1
                if proc.wait():raise RuntimeError(path)
            return (n,h.hexdigest())
        result['indexed_intervals']={}
        for region in intervals:
            x=indexed(src,region);y=indexed(direct,region);z=indexed(pkg/'reads.bam',region)
            assert x==y==z and x[0]>0
            result['indexed_intervals'][region]=dict(records=x[0],ordered_alignment_fields_sha256=x[1])
        result['archived_BAI_note']='Original ENA BAI URL served an empty HTML directory. A fresh samtools index of the complete original BAM served as the source for these queries. Direct and packaged marked BAMs used the actual 2.0.76 indexes.'
    (out/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
