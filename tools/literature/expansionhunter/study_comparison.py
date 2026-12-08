"""Compare P179 catalog calls on external public Illumina data to matched HPRC assemblies and anchored fragments."""
import argparse, collections, csv, json, re
from pathlib import Path
L,R=72787694,72787757
def tally(items):return dict(sorted(collections.Counter(items).items()))
def genotype(pair):return '/'.join(str(x) for x in sorted(pair))
def spanning(path,left,right):
    evidence=collections.defaultdict(set);reads=0
    for line in path.open():
        if line.startswith('@'):continue
        f=line.rstrip().split('\t');flag=int(f[1]);pos=int(f[3])-1
        if flag&(4|256|512|1024|2048) or int(f[4])<20 or pos>L-5 or pos+1000<L or '*' in f[9:11]:continue
        q=0;proj={}
        for raw,op in re.findall(r'(\d+)([MIDNSHP=X])',f[5]):
            span=int(raw)
            if op in 'M=X':
                for i in range(max(pos,L-5),min(pos+span,R+5)):proj[i]=q+i-pos
                q+=span;pos+=span
            elif op in 'IS':q+=span
            elif op in 'DN':
                if op=='D':
                    for i in range(max(pos,L-5),min(pos+span,R+5)):proj[i]=None
                pos+=span
        if not all(i in proj for i in range(L-5,R+5)):continue
        lp=[proj[i] for i in range(L-5,L)];rp=[proj[i] for i in range(R,R+5)]
        if None in lp+rp or lp!=list(range(lp[0],lp[0]+5)) or rp!=list(range(rp[0],rp[0]+5)):continue
        seq=f[9];qual=f[10]
        if ''.join(seq[i]for i in lp)!=left or ''.join(seq[i]for i in rp)!=right:continue
        ids=list(range(lp[-1]+1,rp[0]));allele=''.join(seq[i]for i in ids)
        if not allele or len(allele)%3 or set(allele)-set('ACGT') or any(ord(qual[i])-33<20 for i in lp+ids+rp):continue
        reads+=1;evidence[f[0]].add(len(allele)//3)
    hist=tally(next(iter(v))for v in evidence.values()if len(v)==1)
    return dict(reads=reads,fragments=sum(hist.values()),conflicting=sum(len(v)>1 for v in evidence.values()),lengths=hist)
def main(root):
    root=root.resolve();ref=root/'refs';panel=root/'panel';cohort=json.loads((panel/'selection.json').read_text())
    seq=b''.join((ref/'GRCh38-chr16.fa').read_bytes().splitlines()[1:]).decode()
    haps=json.loads((ref/'HPRC-alleles.json').read_text())
    donors={i.split('.')[0] for i in haps if i.endswith(('.pat','.mat'))}
    discord=[];results={};sums=collections.Counter()
    for n,info in cohort.items():
        locus=json.loads((panel/n/'original.json').read_text())['LocusResults']['ZFHX3'];a=locus['Variants']['ZFHX3'];pair=sorted(map(int,a['Genotype'].split('/')))
        assert a['ReferenceRegion']=='chr16:72787694-72787757' and a['RepeatUnit']=='RCC'
        m=json.loads((panel/n/'region.json').read_text());sums['retained_alignments']+=m['sam_records'];sums['excluded_other_chromosome_mates']+=m['excluded_other_chromosome_mates']
        sp=spanning(panel/n/'region.sam',seq[L-5:L],seq[R:R+5]);r=dict(genotype=genotype(pair),ci=a['GenotypeConfidenceInterval'],coverage=locus['Coverage'],spanning=sp)
        for k in ('reads','fragments','conflicting'):sums[k]+=sp[k]
        truth=[haps.get(n+'.'+p) for p in ('pat','mat')]
        if all(truth):
            obs=sorted(h['units'] for h in truth);r['assembly']=genotype(obs);r['agreement']=sum((collections.Counter(obs)&collections.Counter(pair)).values())
            if obs!=pair:discord.append(dict(caller=r['genotype'],assembly=r['assembly'],ci=r['ci'],caller_spanning=a['CountsOfSpanningReads'],anchored_fragment_lengths=sp['lengths']))
        results[n]=r
    (root/'private-external-comparison.json').write_text(json.dumps(results,indent=2)+'\n')
    matched=[r for r in results.values()if 'assembly'in r];members=[v for k,v in haps.items()if k.endswith(('.pat','.mat'))]
    summary=dict(status='PASS',public_samples=len(cohort),IGSR_stratified_samples=sum(i['stratified']for i in cohort.values()),stratified_populations=len({i['population']for i in cohort.values()if i['stratified']}),complete_HPRC_alleles=len(members),HPRC_donors_with_any_haplotype=len(donors),HPRC_donors_with_both_haplotypes=sum(n+'.pat'in haps and n+'.mat'in haps for n in donors),HPRC_donors_absent_from_IGSR_indices=len(donors-cohort.keys()),matched_diploid_donors=len(matched),matched_diploid_both_lengths_exact=sum(r['assembly']==r['genotype']for r in matched),matched_alleles_multiset=sum(r['agreement']for r in matched),matched_allele_denominator=2*len(matched),public_panel_genotypes=tally(r['genotype']for r in results.values()),HPRC_haplotype_lengths=tally(x['units'] for x in members),HPRC_alleles_with_non_GGC=sum(any(k!='GGC' and v for k,v in a['codons'].items())for a in members),coverage_range=[min(r['coverage']for r in results.values()),max(r['coverage']for r in results.values())],anchored_supported_alleles_per_sample=tally(sum(a in r['spanning']['lengths']for a in map(int,r['genotype'].split('/')))for r in results.values()),source_QC_totals=dict(sums),discordances=discord,assembly_source=json.loads((ref/'HPRC-method.json').read_text()),scope='External concordance only. The publication reports 27 HPRC controls in aggregate without a donor list. This analysis includes no known expanded case.')
    rows=list(csv.DictReader((root/'S5-distribution.tsv').open(),delimiter='\t'))
    source_signatures={tuple(int(row[k]) for k in ('length','ggt','gac','agt','cgc')) for row in rows}
    signatures=[(v['units'],*(v['codons'].get(k,0) for k in ('GGT','GAC','AGT','CGC'))) for v in members]
    summary['S5_interruption_count_signature_comparison']=dict(published_classes=len(rows),unique_count_signatures=len(source_signatures),assembly_alleles_tested=len(signatures),present_in_S5=sum(k in source_signatures for k in signatures),absent_from_S5=sum(k not in source_signatures for k in signatures),scope='Counts the same length and four interruption-copy columns. Different positions can have identical count signatures; this establishes no sequence identity.')
    assert len(results)==91 and len(matched)==39 and len(discord)==1
    (root/'STUDY-PUBLIC-CONTROLS.json').write_text(json.dumps(summary,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
