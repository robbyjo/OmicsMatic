"""Verify deposited mouse alleles directly in complete read pairs assigned to the original primer design."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path

from study_tables import rc,sheet,table


def rows(path):
    with path.open() as fp:return list(csv.DictReader(fp,delimiter='\t'))


def read_pair_check(run,root,design,wanted,prefixes):
    bases=defaultdict(Counter)
    good=0;n=0
    paths=[root/(run+'_'+str(i)+'.fastq.gz') for i in (1,2)]
    with gzip.open(paths[0],'rt') as left,gzip.open(paths[1],'rt') as right:
        while True:
            name1=left.readline().split();name2=right.readline().split()
            if not name1 and not name2:break
            assert name1 and name2 and name1[0].replace('/1','')==name2[0].replace('/2','')
            x=left.readline().rstrip();y=right.readline().rstrip()
            assert left.readline().startswith('+') and right.readline().startswith('+')
            qx=left.readline().rstrip();qy=right.readline().rstrip()
            n+=1
            ids=[]
            for first,second,switched in [(x,y,False),(y,x,True)]:
                for key in prefixes.get((first[:12],second[:12]),[]):
                    info=design[key]
                    if first.startswith(info['F-sp'].upper()) and second.startswith(info['R-sp'].upper()):
                        ids.append((key,switched))
            if len(ids)!=1: continue
            good+=1;key,switched=ids[0]
            if key not in wanted:continue
            if switched:x,y,qx,qy=y,x,qy,qx
            reverse_read=rc(y);reverse_quality=qy[::-1]
            for v,idx in wanted[key]:
                refseq=design[key]['Amplicon'].upper()
                assert refseq[idx]==v['ref']
                alleles=set()
                for seq,quals,m in [(x,qx,idx),(reverse_read,reverse_quality,idx-(len(refseq)-len(y)))]:
                    # A five-base exact flank on each side guards against clipping and nearby indels.
                    if m<5 or m+6>len(seq) or ord(quals[m])-33<20:continue
                    if seq[m-5:m]==refseq[idx-5:idx] and seq[m+1:m+6]==refseq[idx+1:idx+6] and seq[m] in 'ACGT':
                        alleles.add(seq[m])
                if len(alleles)==1:bases[(v['chrom'],v['pos'],v['ref'],v['alt'],key)][next(iter(alleles))]+=1
    return n,good,bases


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for field in ['refs','prepared','reads','out']:p.add_argument('--'+field,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(mode=0o700)
    workbook=next(a.refs.glob('P165*MOESM4_ESM.xlsx'))
    design={x['Assay_ID']:x for x in sheet(workbook,'Supp. Table 7')}
    lifted={x['ID']:x for x in rows(a.prepared/'all-panels.tsv')}
    proposed=rows(a.prepared/'expected-sites.tsv')
    prefixes=defaultdict(list)
    for k,r in design.items():prefixes[(r['F-sp'].upper()[:12],r['R-sp'].upper()[:12])].append(k)
    outcomes=[];site_rows=[];details=[]
    for row in rows(a.prepared/'selected-runs.tsv'):
        if row['study']!='P165':continue
        run=row['run'];want=defaultdict(list)
        sites=[v for v in proposed if v['run']==run]
        for v in sites:
            for key,x in lifted.items():
                if x['Chromosome']==v['chrom'] and int(x['TargetStart'])<=int(v['pos'])<=int(x['TargetEnd']):
                    want[key].append((v,int(v['pos'])-int(x['AmpliconStart'])))
        n,mapped,observed=read_pair_check(run,a.reads,design,want,prefixes)
        assert n==int(row['read_pairs'])
        outcomes.append(dict(run=run,total=n,assigned=mapped))
        for v in sites:
            per_key=[];d=Counter()
            for key,dc in observed.items():
                if key[:4]!=(v['chrom'],v['pos'],v['ref'],v['alt']):continue
                total=sum(dc.values());d.update(dc)
                if dc[v['alt']]:per_key.append(dc[v['alt']]/total)
                details.append(dict(run=run,allele=v['chrom']+':'+v['pos']+':'+v['ref']+':'+v['alt'],assay=key[-1],
                                    depth=total,alternate=dc[v['alt']],fraction=dc[v['alt']]/total))
            total=sum(d.values());alt=d[v['alt']]
            site_rows.append(dict(run=run,chrom=v['chrom'],pos=v['pos'],ref=v['ref'],alt=v['alt'],
                  positive_assays=len(per_key),verified_fragments=total,alternate_fragments=alt,
                  observed_fraction=alt/total if total else None,original_fraction=float(v['published_baf'])))
    table(a.out/'libraries.tsv',list(outcomes[0]),outcomes)
    table(a.out/'sites.tsv',list(site_rows[0]),site_rows)
    table(a.out/'per-assay.tsv',list(details[0]),details)
    result=dict(libraries=len(outcomes),total_read_pairs=sum(r['total'] for r in outcomes),
                exact_unique_complete_primer_pair_assignments=sum(r['assigned'] for r in outcomes),examined_sites=len(site_rows),
                sites_with_alt_fragments=sum(r['alternate_fragments']>0 for r in site_rows),
                sites_supporting_two_or_more_distinct_assays=sum(r['positive_assays']>=2 for r in site_rows),
                per_assay_allele_count_rows=len(details),
                min_observed_alt_fragments=min(r['alternate_fragments'] for r in site_rows),
                max_observed_alt_fragments=max(r['alternate_fragments'] for r in site_rows),
                max_absolute_difference_from_original_baf=max(abs(r['observed_fraction']-r['original_fraction']) for r in site_rows if r['observed_fraction'] is not None))
    (a.out/'primer-comparison.json').write_text(json.dumps(result,indent=2)+'\n')
