"""Read the deposited mouse study workbooks and check primer placements against GRCm39."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

RUNS = {'P056': ['SRR35365290','SRR35365300','SRR35365217','SRR35364840','SRR35364914'],
        'P165': ['SRR36108292','SRR36108084','SRR36108249','SRR36108229']}


def sheet(path, name):
    with ZipFile(path) as archive:
        workbook = ET.fromstring(archive.read('xl/workbook.xml'))
        sheets = [x.get('name') for x in workbook.findall('.//{*}sheet')]
        strings = [''.join(x.itertext()) for x in ET.fromstring(archive.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in archive.namelist() else []
        table = ET.fromstring(archive.read(f'xl/worksheets/sheet{sheets.index(name)+1}.xml'))
        rows=[]
        for row in table.findall('.//{*}sheetData/{*}row'):
            data={}
            for cell in row.findall('{*}c'):
                col=re.match('[A-Z]+',cell.get('r'))[0]
                val=cell.findtext('{*}v','')
                if cell.get('t')=='s' and val: val=strings[int(val)]
                if cell.get('t')=='inlineStr': val=''.join(cell.find('{*}is').itertext())
                if val!='': data[col]=val
            if data: rows.append(data)
        header=rows[0]
        return [{label:r.get(col,'') for col,label in header.items()} for r in rows[1:]]


def rc(sequence):
    return sequence.upper().translate(str.maketrans('ACGT','TGCA'))[::-1]


class Reference:
    def __init__(self, fasta):
        self.handle=fasta.open('rb')
        with Path(str(fasta)+'.fai').open() as fp:
            self.index={r[0]:list(map(int,r[1:5])) for r in csv.reader(fp,delimiter='\t')}

    def fetch(self, chrom, first, last):
        size,base,nb,nw=self.index[chrom]
        assert 1<=first<=last<=size
        a,e=first-1,last-1
        start=base+(a//nb)*nw+a%nb
        end=base+(e//nb)*nw+e%nb
        self.handle.seek(start)
        return self.handle.read(end-start+1).replace(b'\n',b'').decode().upper()


def chain_blocks(path):
    blocks=defaultdict(list)
    with gzip.open(path,'rt') as stream:
        for line in stream:
            fields=line.split()
            if not fields: continue
            if fields[0]=='chain':
                chrom,qchrom,sign=fields[2],fields[7],fields[9]
                start,query,qsize=int(fields[5]),int(fields[10]),int(fields[8])
                continue
            n=int(fields[0])
            blocks[chrom].append((start,start+n,query,qchrom,sign,qsize))
            if len(fields)==3:
                start+=n+int(fields[1]);query+=n+int(fields[2])
    return blocks


def table(path, fields, rows):
    with path.open('x',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        out.writeheader();out.writerows(rows)


def ctnnb1_snv_candidates(refs,reference,protein):
    """Enumerate individual coding-base changes across both mouse Ctnnb1 RefSeq transcripts."""
    match=re.fullmatch(r'p\.([A-Z])(\d+)([A-Z*])',protein)
    if not match:return set()
    base='TCAG'
    genetic=dict(zip([a+b+c for a in base for b in base for c in base],
                     'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
    observed=[]
    with gzip.open(refs/'ncbiRefSeqCurated.txt.gz','rt') as stream:
        for f in csv.reader(stream,delimiter='\t'):
            if f[12]!='Ctnnb1':continue
            assert f[3]=='+' and f[2]=='chr9' and f[1] in {'NM_007614.3','NM_001165902.1'}
            pos=[]
            for left,right in zip(f[9].strip(',').split(','),f[10].strip(',').split(',')):
                pos.extend(range(max(int(left),int(f[6]))+1,min(int(right),int(f[7]))+1))
            idx=3*(int(match[2])-1)
            triplet=pos[idx:idx+3]
            codon=''.join(reference.fetch(f[2],n,n) for n in triplet)
            assert genetic[codon]==match[1]
            candidates=set()
            for i,gpos in enumerate(triplet):
                for allele in base:
                    if allele!=codon[i] and genetic[codon[:i]+allele+codon[i+1:]]==match[3]:
                        candidates.add((f[2],gpos,codon[i],allele))
            observed.append(candidates)
    assert len(observed)==2 and observed[0]==observed[1]
    return observed[0]


def panel(refs, workbook, reference, out):
    rs=sheet(workbook,'Supp. Table 7')
    blocks=chain_blocks(refs/'mm10ToMm39.over.chain.gz')
    panels=defaultdict(list)
    source_matches=0
    for row in rs:
        chrom=row['Chr']; left=int(row['From']);right=int(row['To'])
        design=row['Amplicon'].upper();fwd=row['F-sp'].upper();rev=rc(row['R-sp'])
        assert len(design)==int(row['Len'])==right-left+1
        assert design.startswith(fwd) and design.endswith(rev)
        source_matches+=reference.fetch(chrom,left,right)==design
        hits=[]
        for a,b,q,contig,sign,qsize in blocks[chrom]:
            if a<=left-1 and right<=b:
                x,y=q+left-1-a,q+right-a
                lo,hi=(x+1,y) if sign=='+' else (qsize-y+1,qsize-x)
                source=reference.fetch(contig,lo,hi)
                assert (source if sign=='+' else rc(source))==design
                hits.append((contig,lo,hi,sign))
        assert len(hits)==1
        c,lo,hi,sign=hits[0]
        l,r=(len(fwd),len(rev)) if sign=='+' else (len(rev),len(fwd))
        panels[row['Panel']].append(dict(ID=row['Assay_ID'],Chromosome=c,AmpliconStart=lo,
            AmpliconEnd=hi,TargetStart=lo+l,TargetEnd=hi-r,Pool=row['Pool']))
    assert len(rs)==1095 and len({x['Assay_ID'] for x in rs})==1095 and source_matches==0
    for key,rows in panels.items():
        table(out/(key+'.tsv'),list(rows[0]),rows)
    combined=sum(panels.values(),[])
    table(out/'all-panels.tsv',list(combined[0]),combined)
    genes=sheet(workbook,'Supp. Table 4')
    return dict(panels={k:len(v) for k,v in panels.items()},pool_count=len({r['Pool'] for r in rs}),
                uniquely_anchored_primers=len(rs),exact_contiguous_mm39_lifts=len(rs),
                matches_at_unconverted_coordinates=source_matches,listed_genes=len([g for g in genes if g['Gene']]))


def calls(refs, workbook, reference, out):
    cases=sheet(workbook,'Supp. Table 5')
    cohorts={}
    for pid in RUNS:
        with (refs/(pid+'-runs.tsv')).open() as fp:
            cohorts[pid]=[r for r in csv.DictReader(fp,delimiter='\t') if r['library_strategy']=='AMPLICON']
    for pid,seq in cohorts.items(): assert all(r['library_layout']=='PAIRED' for r in seq),pid
    amino=defaultdict(set); by=defaultdict(list); positions=defaultdict(set)
    delta=Counter(); flags=Counter(); signed=[]; vafs=[]
    for item in cases:
        idx=item['ID'];vaf=float(item['BAF_ampseq']);vafs.append(vaf)
        chrom,pos,ref,alt=item['Mutation'].split('_');chrom='chr'+chrom;pos=int(pos)
        assert reference.fetch(chrom,pos,pos)==ref
        amino[item['SYMBOL'],item['Protein_effect']].add((chrom,pos,ref,alt))
        positions[idx].add((chrom,pos,ref,alt))
        by[idx].append(dict(study='P165',gene=item['SYMBOL'],protein=item['Protein_effect'],chrom=chrom,
                            pos=pos,ref=ref,alt=alt,published_baf=item['BAF_ampseq'],published_noise=item['Noise_threshold']))
        flags[item['Filters']]+=1
        if item['Noise_threshold'] in ('','NA'):delta['missing']+=1
        else:
            noise=float(item['Noise_threshold']);signed.append(vaf-noise)
            delta['below' if vaf<noise else 'above' if vaf>noise else 'equal']+=1
    assert len(cases)==844 and len(by)==202 and set(by)<={x['sample_alias'] for x in cohorts['P165']}
    p056=defaultdict(set);published={}
    for part,label,file_id,key,gene,protein in [('ED_Fig_3g','early',11,'sample','gene','amino.acid.change'),
                                              ('ED_Fig_8d','rescue',16,'Donor_ID','Gene','AA_change')]:
        rows=sheet(next(refs.glob(f'P056*MOESM{file_id}_ESM.xlsx')),part)
        chosen=[r for r in rows if r.get('Seq_method')=='Amplicon_seq']
        published[part]=dict(released_rows=len(rows),amplicon_rows=len(chosen),
                            amplicon_samples=len({r[key] for r in chosen}))
        for r in chosen:p056[r[key]].add((r[gene],r[protein]))
    tests=[];selected=[];no_coordinates=0;transcript_resolved=0
    for pid,ids in RUNS.items():
        for accession in ids:
            chosen=[r for r in cohorts[pid] if r['run_accession']==accession]
            assert len(chosen)==1
            run=chosen[0];sid=run['sample_alias']
            selected.append(dict(study=pid,run=accession,read_pairs=run['read_count'],fastq_ftp=run['fastq_ftp'],
                                 fastq_md5=run['fastq_md5'],fastq_bytes=run['fastq_bytes']))
            if pid=='P165':
                for v in by.get(sid,[]):tests.append(dict(run=accession,**v))
            else:
                for key in sorted(p056[sid]):
                    source=amino[key]
                    if re.fullmatch(r'Ctnnb1(?:_[12])?',key[0]):
                        coding=ctnnb1_snv_candidates(refs,reference,key[1])
                        if source:assert source<=coding
                        elif len(coding)==1:
                            source=coding
                            transcript_resolved+=1
                    if len(source)!=1:no_coordinates+=1;continue
                    chrom,pos,ref,alt=next(iter(source))
                    tests.append(dict(run=accession,study=pid,gene=key[0],protein=key[1],chrom=chrom,pos=pos,
                                      ref=ref,alt=alt,published_baf='',published_noise=''))
    table(out/'selected-runs.tsv',list(selected[0]),selected)
    table(out/'expected-sites.tsv',list(tests[0]),tests)
    table(out/'published-call-audit.tsv',['ID','Mutation','BAF_ampseq','Noise_threshold','Amplicon_count','Filters'],cases)
    return dict(P056=dict(amplicon_runs=len(cohorts['P056']),published=published,matched_ENA_aliases=len(set(p056)&{r['sample_alias'] for r in cohorts['P056']}),
                         selected_sequencing_runs=len(RUNS['P056']),checked_sites=sum(r['study']=='P056' for r in tests),
                         selected_display_labels_resolved_by_two_identical_refseq_CDSs=transcript_resolved,
                         other_selected_protein_calls_without_unique_independent_coordinate=no_coordinates),
                P165=dict(amplicon_runs=len(cohorts['P165']),unique_call_rows=len(cases),distinct_sample_ids=len(by),
                          all_call_sample_ids_match_ENA=True,unique_grcm39_reference_alleles_verified=len(set.union(*positions.values())),
                          published_filters=dict(flags),published_site_threshold_comparison=dict(delta),
                          minimum_reported_ampseq_baf=min(vafs),all_baf_at_least_paper_cutoff=all(x>=.0001 for x in vafs),
                          selected_sequencing_runs=len(RUNS['P165']),checked_sites=sum(r['study']=='P165' for r in tests)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('refs','fasta','out'):p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(mode=0o700)
    ref=Reference(a.fasta)
    wb=next(a.refs.glob('P165*MOESM4_ESM.xlsx'))
    evidence=calls(a.refs,wb,ref,a.out)
    evidence['P165']['design']=panel(a.refs,wb,ref,a.out)
    (a.out/'tables.json').write_text(json.dumps(evidence,indent=2)+'\n')
