"""Recompute original ZFHX3 normal-allele denominators, clinical table counts and the two printed build catalogs."""
import argparse,collections,csv,hashlib,json,re,sys
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as E
from study_panel import CATALOG
BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC10806739.1/'
def sha(b):return hashlib.sha256(b).hexdigest()
def tsv(path,rows):
    with path.open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def data(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def classes(text):
    rr=[]
    # The description is free text. All seven right-hand fields are numeric.
    rx=r"(.+?)\s+(\d+)\s+(\d+(?:\.\d+)?)%\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*"
    for ln in text.splitlines():
        m=re.fullmatch(rx,ln.strip())
        if m:
            v,count,pct,units,*motifs=m.groups()
            rr.append(dict(zip(('variation','count','reported_percent','length','ggt','gac','agt','cgc'),[' '.join(v.split()),int(count),float(pct),int(units),*map(int,motifs)])))
    assert len(rr)==27 and len({r['variation'] for r in rr})==27
    return rr
def main(root):
    ref=root/'refs';ref.mkdir(exist_ok=True,parents=True)
    for n in ('mmc1.pdf','PMC10806739.1.xml'):
        if not (ref/n).exists():(ref/n).write_bytes(urlopen(BASE+n).read())
    if (ref/'pypdf.whl').exists():sys.path.insert(0,str((ref/'pypdf.whl').resolve()))
    from pypdf import PdfReader
    p=PdfReader(ref/'mmc1.pdf');assert len(p.pages)==23
    paper=E.parse(ref/'PMC10806739.1.xml')
    s5=classes(p.pages[20].extract_text());tsv(root/'S5-distribution.tsv',s5)
    if (ref/'S5-poppler.txt').exists():assert classes((ref/'S5-poppler.txt').read_text())==s5
    total=sum(r['count']for r in s5);assert total==2299
    lengths=collections.Counter();motifs={}
    for row in s5:lengths[row['length']]+=row['count']
    for name in ('ggt','gac','agt','cgc'):
        motifs[name]=dict(alleles_with_motif=sum(r['count']for r in s5 if r[name]),motif_copies=sum(r[name]*r['count']for r in s5))
    published=collections.defaultdict(dict)
    text=p.pages[10].extract_text()
    for label,name in [('27 Long Read controls','HPRC'),('SweGene','SweGen'),('In-house dataset','inhouse')]:
        m=re.search(r'^'+label+r'\s+((?:[0-9]+\s+){12}[0-9]+)',text,re.M);assert m
        published[name].update(zip(range(14,27),map(int,m[1].split())))
    assert '52' in text and '27' in text
    plot=[dict(length=i,SweGen=published['SweGen'][i],inhouse=published['inhouse'][i],HPRC=published['HPRC'][i],S5_classes=lengths[i],S5_minus_S1_controls=lengths[i]-published['SweGen'][i]-published['inhouse'][i])for i in range(14,27)]
    tsv(root/'S1-vs-S5.tsv',plot)
    tab=[];mixed=[]
    for tt in paper.findall('.//table-wrap'):
        rows=[[' '.join(''.join(c.itertext()).split())for c in tr] for tr in tt.findall('.//tr')]
        loc=lambda pred:next(r[1:]for r in rows if pred(r[0].lower()))
        a=loc(lambda k:'short-read' in k and 'allele 1'in k);b=loc(lambda k:'short-read' in k and 'allele 2'in k);status=loc(lambda k:'result: zfhx3' in k)
        long=next((r[1:]for r in rows if 'long-read' in r[0].lower()and 'allele 1'in r[0].lower()),[None]*len(a))
        assert len(a)==len(b)==len(status)==len(long)
        for x,y,l,s in zip(a,b,long,status):
            if x.isdigit() and y.isdigit():
                tab.append(dict(publication_table=tt.get('id'),first=int(x),second=int(y),classification=s))
                if l and l.isdigit():mixed.append(dict(short=int(x),long=int(l),difference=int(l)-int(x)))
    exp=[r['first'] for r in tab if r['classification']=='expanded']
    assert len(exp)==8 and sorted(mixed,key=lambda r:r['short'])==[dict(short=52,long=57,difference=5),dict(short=56,long=74,difference=18)]
    source_roi={}
    im=p.pages[21]['/Resources']['/XObject']
    for build,key,region in [('hg19','/Im129','16:72821593-72821656'),('hg38','/Im130','16:72787694-72787757')]:
        c=CATALOG.copy();c['ReferenceRegion']=region;catalog=ref/('P179-ZFHX3-'+build+'.json')
        if not catalog.exists():catalog.write_text(json.dumps([c],indent=2)+'\n')
        assert json.loads(catalog.read_bytes())==[c]
        block=im[key]
        source_roi[build]=dict(object=key,width=block['/Width'],height=block['/Height'],uncompressed_image_sha256=sha(block.get_data()),reference_region=region,locus_structure=c['LocusStructure'],transcribed_catalog_sha256=sha(catalog.read_bytes()))
    stats=dict(status='PASS',source_supplement=BASE+'mmc1.pdf',supplement_sha256=sha((ref/'mmc1.pdf').read_bytes()),primary_source_sha256=sha((ref/'PMC10806739.1.xml').read_bytes()),reference_catalog_images=source_roi,source_S5_classes=len(s5),source_S5_caption_alleles=2300,sum_listed_alleles=total,unallocated_alleles=2300-total,sum_printed_class_percents=round(sum(r['reported_percent']for r in s5),5),all_printed_class_percents_match_denominator_2300=all(abs(100*r['count']/2300-r['reported_percent'])<=.0050000001 for r in s5),weighted_length=dict(sorted(lengths.items())),weighted_motifs=motifs,canonical_reference_structure_alleles=s5[0]['count'],listed_alleles_with_any_internal_non_GGC_motif=sum(r['count']for r in s5 if r['ggt']+r['gac']+r['agt']>0),S1_versus_S5=plot,S1_total_per_cohort={k:sum(v.values()) for k,v in published.items()},S1_HPRC_caption_alleles=52,main_figure3_HPRC_individuals=27,phenotypic_tables_reported_shortread_genotypes=len(tab),clinical_tables_expanded_call_counts=dict(collections.Counter(exp)),clinical_tables_normal_count=sum(r['classification']=='normal' for r in tab),expanded_longread_pairs=mixed,clinical_validation_note='Two paired long-read estimates exceed their short-read estimates. The full expanded and control cohorts were not available as individual genotypes or alignments. S5 is available at class-count level.')
    # Capture a disagreement between original figure captions without harmonizing their values.
    fig={n:' '.join(p.pages[i-1].extract_text().split()) for n,i in [('S2',12),('S10',15),('S12',16),('S14',17),('S15',18),('S2_table',19)]}
    def read_count(n,pattern):return int(re.search(pattern,fig[n]).group(1))
    figures=dict(S2_expanded_long=read_count('S2',r'to (\d+) GGC units'),S10_short=read_count('S10',r'expanded allele of (\d+) units'),S10_expanded_long=read_count('S10',r'close to the (\d+) units'),S12_short=read_count('S12',r'sequencing was (\d+) units'),S12_expanded_long=read_count('S12',r'length of (\d+) units'),S14_expanded_long=read_count('S14',r'Estimated length is (\d+)'),S15_expanded_long=read_count('S15',r'Estimated length is (\d+)'))
    assert figures==dict(S2_expanded_long=57,S10_short=52,S10_expanded_long=54,S12_short=56,S12_expanded_long=74,S14_expanded_long=57,S15_expanded_long=74)
    assert 'causing a failure of the total length estimation' in fig['S2']
    assert 'CCG ZFHX3 exonic 0.07864 1.0' in fig['S2_table']
    stats.update(figure_legend_lengths=figures,explicit_AGT_graph='Figures S2–S9 report failure of total expanded-allele length estimation with the fixed AGT interruption. S10–S13 used an unforced model and S14–S15 are long-read TRVZ visualizations.',EHdn_Table_S2=dict(assembly='hg19',approximate_region='16:72821250-72822088',motif='CCG',raw_P=.07864,bonferroni_P=1.0))
    (root/'STUDY-PUBLISHED.json').write_text(json.dumps(stats,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
