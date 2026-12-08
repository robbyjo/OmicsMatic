"""Targeted original EH5 genotyping on public high-coverage human alignments at the P179 locus."""
import argparse, collections, concurrent.futures, csv, hashlib, json, os, subprocess
from pathlib import Path
from urllib.request import urlopen
SOURCE='https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/'
M5='db2d37c8b7d019caaf2dd64ba3a6f33a'
ENA='https://www.ebi.ac.uk/ena/cram/md5/'+M5
SIZE=90338345
CATALOG={'LocusId':'ZFHX3','LocusStructure':'(RCC)*','ReferenceRegion':'16:72787694-72787757','VariantId':'ZFHX3','VariantType':'Repeat'}
def get(url):return urlopen(url,timeout=180).read()
def run(cmd,**kwargs):return subprocess.run(list(map(str,cmd)),check=True,**kwargs)
def main(root):
    root=root.resolve();refs=root/'refs';panel=root/'panel';panel.mkdir(exist_ok=True)
    fa=refs/'GRCh38-chr16.fa'
    if not fa.exists():
        seq=get(ENA).upper();assert len(seq)==SIZE and hashlib.md5(seq).hexdigest()==M5
        with fa.open('wb') as out:
            out.write(b'>chr16\n')
            for i in range(0,len(seq),70):out.write(seq[i:i+70]+b'\n')
        run(['samtools','faidx',fa])
    assert hashlib.md5(b''.join(fa.read_bytes().splitlines()[1:])).hexdigest()==M5
    catalogs={}
    for assembly,region in [('hg38','16:72787694-72787757'),('hg19','16:72821593-72821656')]:
        c=CATALOG.copy();c['ReferenceRegion']=region
        path=refs/f'P179-ZFHX3-{assembly}.json';path.write_text(json.dumps([c],indent=2)+'\n');catalogs[assembly]=path
    i=refs/'igsr-high-coverage.sequence.index'
    if not i.exists():i.write_bytes(get(SOURCE+'1000G_2504_high_coverage.sequence.index'))
    r=csv.DictReader((line for line in i.open()if not line.startswith('##')),delimiter='\t')
    subjects={};by_pop=collections.defaultdict(set)
    for line in r:
        name,pop,acc=(line[k] for k in ('SAMPLE_NAME','POPULATION','RUN_ID'))
        assert name not in subjects or subjects[name]==(pop,acc)
        subjects[name]=(pop,acc);by_pop[pop].add(name)
    assert len(by_pop)==26 and len(subjects)==2504
    stratum={n for v in by_pop.values()for n in sorted(v)[:2]}
    assert len(stratum)==52
    hprc=json.loads((refs/'HPRC-alleles.json').read_text())
    assembly={n.rsplit('.',1)[0] for n in hprc if n.endswith(('.mat','.pat'))}
    related='additional_698_related/'
    related_index=refs/'1000G_698_related_high_coverage.sequence.index'
    if not related_index.exists():related_index.write_bytes(get(SOURCE+related+related_index.name))
    rurl=related+'20200526_1000G_2504plus698_high_cov_data_reuse_README.txt'
    reuse=refs/rurl.split('/')[-1]
    if not reuse.exists():reuse.write_bytes(get(SOURCE+rurl))
    assert 'consented for full public release of genomic data' in reuse.read_text()
    locations={k:'' for k in subjects};rr=list(csv.reader(related_index.open(),delimiter='\t'))
    for fields in rr:
        n,acc,pop=fields[9],fields[2],fields[10]
        assert fields[0].endswith('/'+n+'.final.cram') and n not in subjects
        subjects[n]=(pop,acc);locations[n]=related
    assert len(rr)==698
    selected=sorted(stratum| (assembly&subjects.keys()))
    sets={n:dict(population=subjects[n][0],accession=subjects[n][1],cohort='2504' if not locations[n] else '698-related',stratified=n in stratum,same_donor_hprc=n in assembly)for n in selected}
    (panel/'selection.json').write_text(json.dumps(sets))
    reg='chr16:72777695-72797757'
    exe=Path.home()/'.local/opt/omicsmatic/expansionhunter/5.0.0/bin/ExpansionHunter'
    def work(n):
        out=panel/n;out.mkdir(exist_ok=True);final=out/'original.json'
        if final.exists():return n
        pop,run_id=subjects[n];url=SOURCE+locations[n]+'data/'+run_id+'/'+n+'.final.cram'
        idx=out/'source.crai'
        if not idx.exists():idx.write_bytes(get(url+'.crai'))
        src=out/'region.sam';bam=out/'region.bam'
        if not bam.exists():
            with src.open('wb') as dest,(out/'read.log').open('wb') as log:
                run(['samtools','view','--no-PG','-h','-T',fa,'-X',url,idx,reg],stdout=dest,stderr=log,cwd=out)
            clean=out/'chromosome.sam';other=0;used=0;seen=False
            with src.open() as f,clean.open('w') as fo:
                for line in f:
                    s=line.rstrip().split('\t')
                    if s[0]=='@SQ':
                        d=dict(v.split(':',1) for v in s[1:])
                        if d['SN']!='chr16':continue
                        assert d['M5']==M5 and int(d['LN'])==SIZE;seen=True
                    elif not s[0].startswith('@'):
                        assert s[2]=='chr16'
                        if s[6] not in ('*','=','chr16'):
                            other+=1;continue
                        used+=1
                    fo.write(line)
            assert used>0 and seen
            run(['samtools','view','--no-PG','-b','-o',bam,clean]);run(['samtools','index',bam])
            (out/'region.json').write_text(json.dumps(dict(source=url,sam_records=used,excluded_other_chromosome_mates=other,region=reg,reference_m5=M5)))
        with (out/'original.log').open('wb') as log:
            run([exe,'--reads',bam,'--reference',fa,'--variant-catalog',catalogs['hg38'],'--output-prefix',out/'original'],stdout=log,stderr=log)
        assert final.is_file();return n
    # One public sample validates the exact catalog naming before additional independent calls.
    work(selected[0])
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:list(pool.map(work,selected[1:]))
    print(len(selected),len(stratum),len(assembly),len(assembly&subjects.keys()))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
