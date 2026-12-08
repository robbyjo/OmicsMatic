"""Recompute accessible P042 denominators and Figure 3 tile arithmetic on the deposited example."""
import argparse, collections, csv, hashlib, io, json, subprocess, zipfile
from pathlib import Path
from xml.etree import ElementTree as ET
from study_seqc import worksheet,write_tsv

def main(root):
    refs=root/'refs';dest=root/'paper';dest.mkdir(exist_ok=True)
    article=refs/'PMC12851938.1.xml'
    paragraphs=[' '.join(''.join(p.itertext()).split()) for p in ET.parse(article).findall('.//body//p')]
    extracts={}
    for term in ('8,935,132','162,988','121 out of 166','population allele frequency ≤5%'):
        para=next(p for p in paragraphs if term in p)
        extracts[term]=hashlib.sha256(para.encode()).hexdigest()
    cohort=1364
    assert any(all(t in p for t in ['10,929,118','1,785,446','208,540']) for p in paragraphs)
    assert any(all(t in p for t in ['78.2%','21.7%','45,266','11 out of 15']) for p in paragraphs)
    assert any(all(t in p for t in ['72.9%','110 out of 1,364','1.25%','17 fusion cases']) for p in paragraphs)
    book=refs/'p042-tables.xlsx'
    rows=list(worksheet(book,12));fields=rows[1]
    participants=[dict(zip(fields,r)) for r in rows[2:] if r and r[0].isdigit()]
    assert len(participants)==len({r['ID'] for r in participants})==cohort
    counts={f:dict(collections.Counter(r[f] for r in participants)) for f in ('Recruitment','PAM50')}
    assert counts['Recruitment']=={'P':904,'R':460}
    assert '904 patients from a prospective cohort and 460 from a retrospective cohort' in next(worksheet(book,1))[0]
    qc=next(r for r in worksheet(book,10) if r[0]=='Mean read depth')
    raw={}
    with zipfile.ZipFile(refs/'p042-code.zip') as z:
        for name in ['df_sv.tsv','df_sv_all.tsv','df_sv_tiles.tsv','df_sig_sv_proportion.tsv']:
            member=next(n for n in z.namelist() if n.endswith('/'+name))
            data=z.read(member); (dest/name).write_bytes(data);raw[name]=list(csv.DictReader(io.StringIO(data.decode()),delimiter='\t'))
        script=z.read(next(n for n in z.namelist() if n.endswith('/structural_variation_and_copy_number_variation_landscape.R')))
    sv=raw['df_sv_all.tsv'];tiles=raw['df_sv_tiles.tsv']
    assert all(len(rows)==10 for rows in raw.values())
    five=5000000
    def get_tile(ch,pos):
        start=(pos-1)//five*five+1
        return ch,start,start+five-1
    def sortkey(t):
        return int(t[0][3:]) if t[0][3:].isdigit() else 100,t[1]
    def pair(a,b):return tuple(sorted([a,b],key=sortkey))
    def inside(c,p,t):return c==t[0] and t[1]<=int(p)<t[2]
    observed={pair(get_tile(r['CHROM1'],int(r['POS1'])),get_tile(r['CHROM2'],int(r['POS2']))) for r in sv}
    # The released example has no terminal or exact-end boundary; guard the tiled bounds.
    assert all(int(r[f'POS{k}']) < get_tile(r[f'CHROM{k}'],int(r[f'POS{k}']))[2] for r in sv for k in [1,2])
    released={(tuple((r['CHROM1'],int(r['START1']),int(r['END1']))),tuple((r['CHROM2'],int(r['START2']),int(r['END2'])))):int(r['n']) for r in tiles}
    table=[]
    for a,b in sorted(observed|set(released)):
        n1=len({r['tumor_id'] for r in sv if inside(r['CHROM1'],r['POS1'],a) and inside(r['CHROM2'],r['POS2'],b)})
        n2=len({r['tumor_id'] for r in sv if inside(r['CHROM1'],r['POS1'],b) and inside(r['CHROM2'],r['POS2'],a)})
        table.append(dict(CHROM1=a[0],START1=a[1],END1=a[2],CHROM2=b[0],START2=b[1],END2=b[2],example=(n1+n2)//2 if a==b else n1+n2,published=released.get((a,b),'')))
    write_tsv(dest/'test-tiles.tsv',table)
    lines=script.decode().splitlines()
    source=[l.strip() for l in lines if l.strip().startswith(('n1 <- df_sv_all','n2 <- df_sv_all','n <- if(x[1]'))]
    assert len(source)==3
    direct="""suppressPackageStartupMessages(library(dplyr))
df_sv_all <- read.delim("df_sv_all.tsv",check.names=FALSE)
regions <- read.delim("test-tiles.tsv",check.names=FALSE)
v <- sapply(seq_len(nrow(regions)), function(i) {
x<-unlist(regions[i,1:3],use.names=FALSE)
y<-unlist(regions[i,4:6],use.names=FALSE)
"""+"\n".join(source)+'\nn\n})\nstopifnot(all(v==regions$example))\nwrite.table(v,"original-counts.tsv",sep="\\t",row.names=FALSE,quote=FALSE)\n'
    (dest/'source-tiles.R').write_text(direct)
    subprocess.run(['Rscript','--vanilla','source-tiles.R'],cwd=dest,check=True)
    result=dict(status='PASS',article_xml_sha256=hashlib.sha256(article.read_bytes()).hexdigest(),paragraph_sha256=extracts,publication=dict(total_somatic=10929118,snv=8935132,indels=1785446,sv=208540,component_sum=8935132+1785446+208540,local=162988,distant_or_interchromosomal=45266,printed_category_sum=162988+45266,unallocated_difference=208540-162988-45266,local_percent=100*162988/208540,distant_percent=100*45266/208540,chr8_chr11_total=15,chr8_chr11_luminal_B=11,chr8_chr11_luminal_B_percent=100*11/15,nrg1_cases=110,nrg1_events=166,nrg1_disruptions=121,nrg1_fusion_cases=17,nrg1_case_percent=100*110/cohort,disruption_percent=100*121/166,nrg1_fusion_case_percent=100*17/cohort),supplement=dict(participants=len(participants),counts=counts,mean_read_depth={'tumor':qc[1],'normal':qc[2]}),source_fig3=dict(commit='ff4d27a3d5f78dae7ffa6587943a315dce12d6fe',script_sha256=hashlib.sha256(script).hexdigest(),source_counter_sha256=hashlib.sha256('\n'.join(source).encode()).hexdigest(),row_counts={n:len(r) for n,r in raw.items()},example_sv_classes=dict(collections.Counter(r['CLASS'] for r in sv)),distinct_tumors_in_example=len({r['tumor_id'] for r in sv}),observed_tile_pairs=len(observed),released_tile_rows=len(released),tested_union=len(table),direct_source_counters_matching=len(table),released_tiles_positive=sum(n>0 for n in released.values()),released_tiles_max=max(released.values()),released_cohort_tiles_recoverable_from_complete_cohort_calls=False,example_available_read_support_fields=False),limitation='The 10-row fragments and clinical workbook do not supply the complete SV VCFs, PON allele counts or manual review labels.')
    (root/'STUDY-PUBLISHED.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
