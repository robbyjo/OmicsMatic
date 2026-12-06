"""Compare author-listed mouse variants to whole-genome alignments of complete public libraries."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import md5
import json
from pathlib import Path
import subprocess

from study_tables import table


def rows(path):
    with path.open() as fp:return list(csv.DictReader(fp,delimiter='\t'))


def align(args, selected):
    args.bams.mkdir(mode=0o700)
    def one(row):
        run=row['run']
        inp=[args.reads/(run+'_'+str(n)+'.fastq.gz') for n in (1,2)]
        for path,size,want in zip(inp,row['fastq_bytes'].split(';'),row['fastq_md5'].split(';')):
            h=md5()
            with path.open('rb') as fp:
                for chunk in iter(lambda:fp.read(1048576),b''):h.update(chunk)
            assert h.hexdigest()==want and path.stat().st_size==int(size)
        dest=args.bams/(run+'.bam')
        with (args.bams/(run+'.align.log')).open('x') as log:
            with subprocess.Popen([str(args.minimap2),'-ax','sr','-t','5',str(args.index),*map(str,inp)],
                                  stdout=subprocess.PIPE,stderr=log) as alignment:
                subprocess.run([args.samtools,'sort','-@','2','-m','100M','-o',str(dest),'-'],
                               stdin=alignment.stdout,check=True)
                alignment.stdout.close()
                assert alignment.wait()==0
        subprocess.run([args.samtools,'index',str(dest)],check=True)
    with ThreadPoolExecutor(3) as executor:list(executor.map(one,selected))


def bases_at_site(bam,chrom,pos):
    """Independent stringent read tally and named-fragment consensus at a one-based coordinate."""
    seen=defaultdict(set)
    strand=Counter(); fragments=defaultdict(Counter)
    for read in bam.fetch(chrom,pos-1,pos):
        if read.flag & 0xF04 or read.mapping_quality<20:continue
        for qi,ri in read.get_aligned_pairs(matches_only=True):
            if ri!=pos-1:continue
            if read.query_qualities[qi]<20:continue
            base=read.query_sequence[qi]
            if base not in 'ACGT':continue
            seen[read.query_name].add(base)
            strand[base]+=1
            if read.is_proper_pair and read.template_length:
                lo=min(read.reference_start,read.next_reference_start)
                hi=lo+abs(read.template_length)
                fragments[(lo+1,hi)][read.query_name]=base
            break
    fragment=Counter(next(iter(base)) for base in seen.values() if len(base)==1)
    return strand,fragment,fragments


def parse_mpileup(s,ref):
    i=0; seq=[]
    while i<len(s):
        c=s[i];i+=1
        if c in '.,':seq.append(ref)
        elif c in 'ACGTNacgtn':seq.append(c.upper())
        elif c=='^':i+=1
        elif c in '+-':
            j=i
            while s[j:j+1].isdigit():j+=1
            i=j+int(s[i:j])
        elif c not in '$*#><':raise ValueError('Unexpected mpileup symbol '+c)
    return Counter(base for base in seq if base in 'ACGT')


def evaluate(args):
    import pysam
    private=[]; public={}
    runs=[r for r in rows(args.prepared/'selected-runs.tsv') if r['study']==args.study]
    check=rows(args.prepared/'expected-sites.tsv')
    designs=rows(args.prepared/'all-panels.tsv')
    for row in runs:
        run=row['run'];path=args.bams/(run+'.bam')
        info=public.setdefault(row['study'],dict(libraries_with_both_mates_verified=0,
                         all_input_read_pairs_mapped_or_accounted=True,examined_sites=0,sites_with_alt_evidence=0,
                         sites_with_at_least_five_alt_fragments=0,sites_assigned_to_two_published_designs=0,
                         all_per_read_bases_match_samtools=True,original_vaf_compared_sites=0))
        info['libraries_with_both_mates_verified']+=1
        # ENA read_count is the number of paired spots. Each has two primary records, including unmapped records.
        records=int(subprocess.check_output([args.samtools,'view','-c','-F','2304',str(path)]))
        assert records==2*int(row['read_pairs']), (run,records,row['read_pairs'])
        with pysam.AlignmentFile(path) as bam:
            for v in [x for x in check if x['run']==run]:
                chrom,pos,ref,alt=v['chrom'],int(v['pos']),v['ref'],v['alt']
                per_read,fragment,spans=bases_at_site(bam,chrom,pos)
                # -x leaves overlapping mates separate, to compare the same per-alignment counting rule.
                # Supplementary alignments are excluded on both independent paths.
                cmd=[args.samtools,'mpileup','-x','-A','-B','--ff','0xF04','-q','20','-Q','20',
                     '-d','10000000','-f',str(args.fasta),'-r',f'{chrom}:{pos}-{pos}',str(path)]
                pileup=subprocess.run(cmd,capture_output=True,text=True,check=True).stdout.strip().split('\t')
                observed=parse_mpileup(pileup[4],ref) if len(pileup)>4 else Counter()
                assert observed==per_read,(run,chrom,pos,dict(observed),dict(per_read))
                fd=sum(fragment.values()); ad=fragment[alt]; vaf=ad/fd if fd else 0
                primer_pairs=set()
                if row['study']=='P165':
                    for target in designs:
                        if target['Chromosome']!=chrom or not int(target['TargetStart'])<=pos<=int(target['TargetEnd']): continue
                        for (lo,hi),names in spans.items():
                            if lo==int(target['AmpliconStart']) and hi==int(target['AmpliconEnd']) and alt in names.values():
                                primer_pairs.add(target['ID'])
                info['examined_sites']+=1
                info['sites_with_alt_evidence']+=ad>0
                info['sites_with_at_least_five_alt_fragments']+=ad>=5
                info['sites_assigned_to_two_published_designs']+=len(primer_pairs)>=2
                known=float(v['published_baf']) if v['published_baf'] else None
                if known is not None: info['original_vaf_compared_sites']+=1
                private.append(dict(run=run,study=row['study'],gene=v['gene'],protein=v['protein'],chrom=chrom,pos=pos,
                                    ref=ref,alt=alt,qualified_reads=sum(per_read.values()),alt_reads=per_read[alt],
                                    consensus_fragments=fd,alt_fragments=ad,observed_vaf=vaf,
                                    original_site_baf=known,verified_primer_pairs=len(primer_pairs)))
    for pid,rec in public.items():
        checked=[r for r in private if r['study']==pid]
        errors=[abs(r['observed_vaf']-r['original_site_baf']) for r in checked if r['original_site_baf'] is not None]
        rec.update(min_alt_fragments=min(r['alt_fragments'] for r in checked),
                   max_alt_fragments=max(r['alt_fragments'] for r in checked),
                   min_fragment_vaf=min(r['observed_vaf'] for r in checked),
                   max_fragment_vaf=max(r['observed_vaf'] for r in checked),
                   maximum_absolute_difference_from_deposited_site_baf=max(errors) if errors else None)
        if pid=='P056':
            rec['sites_assigned_to_two_published_designs']=None
            rec['primer_design_availability']='The published source gives ten genes and protein coverage; historical genomic primer intervals were unavailable.'
    table(args.out/'site-level.tsv',list(private[0]),private)
    with (args.out/'read-comparison.json').open('x') as fp:fp.write(json.dumps(public,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['prepared','bams','fasta','out']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--reads',type=Path);p.add_argument('--minimap2',type=Path)
    p.add_argument('--index',type=Path);p.add_argument('--samtools',default='samtools')
    p.add_argument('--study',choices=['P056','P165'],default='P056')
    p.add_argument('--align',action='store_true')
    a=p.parse_args();a.out.mkdir(mode=0o700)
    if a.align:
        if not all([a.reads,a.index,a.minimap2]):p.error('alignment requires --reads, --index and --minimap2')
        align(a,[r for r in rows(a.prepared/'selected-runs.tsv') if r['study']==a.study])
    evaluate(a)
