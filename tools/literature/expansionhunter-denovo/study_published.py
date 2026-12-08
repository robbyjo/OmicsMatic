"""Read the actual S1/S2 tables and compare the shared segments at successive stages of discovery."""
import argparse,csv,hashlib,json,math,re
from pathlib import Path
from decimal import Decimal
def tsv(p,h,rows):
    with p.open('w')as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(h);w.writerows(rows)
def main(root):
    root=root.resolve();ref=root/'refs';text=(ref/'supplement.txt').read_text();pdf=ref/'mmc1.pdf'
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='74fdbaa405b0fe0a096ece76212539f4b74eedf64395fdc282d3a95a9dc1707d'
    s1=text.split('families chr start end length [kbp] min-seed min-extend min-output min-mac min-markers',1)[1].split('Table S1:',1)[0].strip().splitlines()
    parse_int=lambda v:int(v.replace(',',''))
    families=[]
    for i,line in enumerate(s1,1):
        m=re.fullmatch(r'((?:[1-5], )*[1-5])\s+(16)\s+([0-9,]+)\s+([0-9,]+)\s+([0-9,]+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*',line.strip())
        assert m and m[1]==', '.join(str(n)for n in range(1,i+1))
        families.append([m[2],parse_int(m[3]),parse_int(m[4]),'Families_'+'-'.join(str(n)for n in range(1,i+1)),parse_int(m[5]),*m.group(6,7,8,9,10)])
    assert len(families)==5 and len({(v[1],v[2])for v in families})==4
    tsv(root/'P179-S1.tsv',['chrom','start','end','label','published_kbp','min_seed','min_extend','min_output','min_mac','min_markers'],families)
    match=re.search(r'^16\s+([0-9,]+)\s+([0-9,]+)\s+(CCG)\s+(ZFHX3)\s+(exonic)\s+([\d.]+)\s+([\d.]+)\s*$',text,re.M);assert match
    cs,ce=parse_int(match[1]),parse_int(match[2]);p,bon=Decimal(match[6]),Decimal(match[7])
    assert (cs,ce,p,bon)==(72821250,72822088,Decimal('.07864'),Decimal(1))
    loc=json.loads((ref/'P179-ZFHX3-hg19.json').read_text())[0];tstart,tend=map(int,loc['ReferenceRegion'].split(':')[1].split('-'))
    assert cs<tstart<tend<ce;profiles=[]
    for name,delta in [('as_printed',0),('one_based_closed',1)]:
        d=root/name;d.mkdir(exist_ok=True)
        tsv(d/'candidates.tsv',['chrom','start','end','motif','gene','region','pvalue','bonferroni_p'],[['16',cs-delta,ce,match[3],match[4],match[5],str(p),str(bon)]])
        with (d/'segments.bed').open('w')as f:
            for chrom,st,en,label,*_ in families:f.write(f'{chrom}\t{st-delta}\t{en}\t{label}\n')
        overlaps=[max(0,min(en,ce)-max(st-delta,cs-delta))for _,st,en,*_ in families]
        assert all(v==ce-cs+delta for v in overlaps)
        profiles.append(dict(coordinate_interpretation=name,total_segment_rows=len(families),unique_segments=4,overlaps=overlaps,matched_targeted_interval_bp=tend-tstart))
    out=dict(status='PASS',paper='https://doi.org/10.1016/j.ajhg.2023.11.008',supplement='https://pmc-oa-opendata.s3.amazonaws.com/PMC10806739.1/mmc1.pdf#page=19',source_pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),shared_segments=5,unique_segment_coordinates=4,printed_lengths_kbp=[s[4]for s in families],discovery_stage_rows=2,postdiscovery_rows=3,S2_candidate_count=1,reported_approximate_region_hg19=[cs,ce],motif=match[3],raw_p=float(p),bonferroni_p=float(bon),lower_bound_tests_if_exact_raw_p_and_saturated_ordinary_bonferroni=math.ceil(1/p),exact_test_denominator_available=False,original_anchored_or_paired_read_counts_available=False,patient_EHdn_execution='SKIPPED. Original case/control profiles, group membership, genome-wide test family, and individual reads were unavailable.',original_targeted_catalog_hg19=loc['ReferenceRegion'],interval_profiles=profiles)
    (root/'STUDY-PUBLISHED.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
