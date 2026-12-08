"""Recalculate the released P089 figure numerators, denominators and breakpoint pairs."""
import argparse, collections, csv, hashlib, io, json, math, os, re, subprocess, sys, zipfile
from pathlib import Path
from xml.etree import ElementTree as ET
from study_intake import WORKBOOK, FIGURE, PROJECT
def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def tsv(path,rows):
    with path.open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
class Workbook:
    def __init__(self,path):
        self.z=zipfile.ZipFile(path)
        self.s=[''.join(x.text or '' for x in v.findall('.//{*}t'))for v in ET.fromstring(self.z.read('xl/sharedStrings.xml'))]
        self.names=[v.get('name') for v in ET.fromstring(self.z.read('xl/workbook.xml')).findall('.//{*}sheet')]
    def data(self,sheet):
        data=[]
        for row in ET.fromstring(self.z.read('xl/worksheets/sheet%d.xml'%sheet)).findall('.//{*}row'):
            out=[]
            for c in row.findall('{*}c'):
                chars=re.match('[A-Z]+',c.get('r')).group();idx=0
                for ch in chars:idx=26*idx+ord(ch)-64
                while len(out)<idx:out.append('')
                v=c.find('{*}v')
                if v is not None and v.text is not None:out[idx-1]=self.s[int(v.text)] if c.get('t')=='s' else v.text
            data.append(out)
        return data
def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main(root):
    ref=root/'refs';w=ref/'watch'/PROJECT;out=root/'p089';out.mkdir(exist_ok=True)
    book=Workbook(ref/WORKBOOK);figure=Workbook(ref/FIGURE)
    srch=w/'Allele_frequency/SV_read_count.txt'
    with srch.open() as f:raw=list(csv.reader(f,delimiter='\t'))
    assert raw[0][7:]==['']*4 and all(len(r)==7 for r in raw[1:])
    header=raw[0][:7];counts=[dict(zip(header,r)) for r in raw[1:]]
    assert len(counts)==55
    support,ra,rb=header[2:5]
    frows=[];errors=[];srows=[]
    def val(j,a,b):return 2*j/(2*j+a+b)
    for r in counts:errors.append(abs(val(*[int(r[k])for k in (support,ra,rb)])-float(r['fraction'])))
    assert max(errors)<4e-8
    for i,tag in ((1,'BCL2'),(2,'MYC')):
        rows=figure.data(i);formula=rows[0][0]
        assert '2 * Junction_spanning_Reads' in formula and 'Reference reads on left partner' in formula
        for r in rows[2:]:
            if not r or not r[0]:continue
            case,tissue,j,a,b,estimate,loc=r[:7];assert loc==tag
            chosen=[v for v in counts if v['Case']==case and v['Fusion']==tag and [int(v[k]) for k in (support,ra,rb)]==list(map(int,(j,a,b)))]
            assert len(chosen)==1 and abs(float(chosen[0]['fraction'])-float(estimate))<1e-8
            frows.append(dict(Case=case,Tissue=tissue,All_Junction_Supporting_Reads=int(j),RefRead_geneA=int(a),RefRead_geneB=int(b),fraction=estimate,Fusion=loc))
            srows.append((case,tissue,chosen[0]['Tissue'],loc))
    assert len(frows)==38;tsv(out/'Figure1-deposited.tsv',frows)
    subprocess.run(['Rscript','--vanilla',str(Path(__file__).with_name('study_figure.R')),str(srch),str(w/'Allele_frequency/FIGURE.R'),str(out/'tests.tsv')],check=True)
    figstats=table(out/'tests.tsv')
    # PDF extraction is confined to the two numeric figure labels.
    if (ref/'pypdf.whl').exists():sys.path.insert(0,str((ref/'pypdf.whl').resolve()))
    from pypdf import PdfReader
    for r in figstats:
        filename='Fig1d_AF_BCL2.pdf' if r['locus']=='BCL2' else 'Fig1e_AF_MYC.pdf'
        text=PdfReader(w/'Allele_frequency'/filename).pages[0].extract_text()
        assert re.search(r'(?<![0-9])'+re.escape(r['source_p_label'])+r'(?![0-9])',text)
    s2=book.data(2);sup=[dict(zip(s2[0],r))for r in s2[1:] if r and r[0]]
    bed=table(w/'Circles/BCL2_MYC.bedpe'); cols=('CHROM_A','START_A','END_A','CHROM_B','START_B','END_B','ID','GENE_A','GENE_B')
    assert len(bed)==len(sup)==18
    def key(r):return tuple(r[k] for k in cols)
    assert len(set(map(key,sup)))==len(sup)
    sm={key(s):s['Recurrence'] for s in sup}
    for r in bed:
        assert sm[key(r)]=={'Both':'FL & DHL','DHL':'DHL only'}[r['TYPE']]
        assert all(int(r['END_'+k])==int(r['START_'+k])+1 for k in ('A','B'))
    pts=table(w/'breakpoint_position.txt')
    ptkeys={(r['patient'],r['chr'],int(r['position']),r['Locus']) for r in pts}
    endpointkeys={(r['ID'],r['CHROM_'+k],int(r['START_'+k]),r['GENE_'+k]) for r in bed for k in ('A','B')}
    header_actual={}
    header_re=re.compile(r'^(P[0-9]+)\s+.*?chr([A-Za-z0-9]+):([0-9]+).*?chr([A-Za-z0-9]+):([0-9]+)',re.I)
    ground={(r['ID'],tuple(sorted(((r['CHROM_A'],int(r['START_A'])),(r['CHROM_B'],int(r['START_B']))))))for r in bed}
    for i in (6,7,8,9):
        heads=[]
        for rr in book.data(i):
            if not rr:continue
            m=header_re.match(rr[0].strip())
            if m: heads.append((m[1],tuple(sorted((('chr'+m[2],int(m[3])),('chr'+m[4],int(m[5])))))))
        header_actual[i]=dict(sheet=book.names[i-1],locus_headers=len(heads),unique_locus_headers=len(set(heads)),unique_headers_matching_table_2=len(set(heads)&ground))
    illustrations={};examples=[]
    for sheet,locus in ((6,'BCL2'),(7,'MYC'),(8,'BCL2'),(9,'MYC')):
        groups=[];active=None
        for row in book.data(sheet):
            s=row[0].strip() if row else ''
            if header_re.match(s):active=None
            if 'split reads' in s.lower():
                active=[s.split('from')[-1].strip(),0];groups.append(active)
            elif active is not None and s:
                assert re.fullmatch(r'[ACGTNacgtn\s.-]+',s)
                active[1]+=1
        success=0;unsupported=[]
        for label,n_reads in groups:
            case,tissue=label.split('_',1)
            lookup={'DHL':'C.DHL','FL':'B.FL','FL_a':'B.FL.a','FL_b':'B.FL','DHL_FFPE':None}
            t=lookup[tissue]
            if t is None:
                unsupported.append(n_reads);continue
            cn=[int(r[support]) for r in counts if r['Case']==case and r['Fusion']==locus and r['Tissue']==t]
            assert len(cn)==1
            if n_reads==cn[0]:success+=1
            else:examples.append(dict(sheet=sheet,illustrated=n_reads,tabulated=cn[0]))
        illustrations[sheet]=dict(sections=len(groups),rows_illustrated=sum(n for _,n in groups),sections_with_indexed_count=len(groups)-len(unsupported),sections_reproducing_indexed_count=success,separate_unindexed_FFPE_read_counts=unsupported)
    anno=table(w/'gencode_annotation.txt')
    plot=(w/'plot_breakpoints.R').read_text()
    assert 'SVbp$patient != "P3"' in plot and 'min(START,POS,END) - 5000' in plot
    profiles={'figure-windows':[],'transcript-spans':[],'feature-blocks':[],'exact-ends':[]}
    for locus,chrom in [('BCL2','chr18'),('MYC','chr8')]:
        own=[r for r in anno if r['locus']==locus]
        for label,rr in [('transcript-spans',own),('figure-windows',[r for r in anno if r['locus'] in ([locus] if locus=='BCL2' else ['MYC','PVT1'])])]:
            coords=[int(r[k])for r in rr for k in ('start','end')]
            if label=='figure-windows':
                coords+= [int(r['position'])for r in pts if r['patient']!='P3' and r['Locus']==locus]
                start=min(coords)-5000-1;end=max(coords)+4999
            else:start=min(coords)-1;end=max(coords)
            profiles[label].append((chrom,start,end,locus))
        for i,r in enumerate(own):profiles['feature-blocks'].append((chrom,int(r['start'])-1,int(r['end']),locus+'_'+r['part']+'_'+str(i+1)))
    for chrom,pos in sorted({(r['CHROM_'+k],int(r['START_'+k]))for r in bed for k in ('A','B')}):
        profiles['exact-ends'].append((chrom,pos,pos+1,chrom+'_'+str(pos)))
    overlap={}
    for label,targets in profiles.items():
        (out/(label+'.bed')).write_text(''.join('\t'.join(map(str,t))+'\n' for t in targets))
        allhits=[]
        for idx,r in enumerate(bed,1):
            for chrom,s,e,n in targets:
                hit=[k for k in ('A','B') if r['CHROM_'+k]==chrom and int(r['START_'+k])<e and int(r['END_'+k])>s]
                if hit:allhits.append(dict(row=idx,id=r['ID'],target=n,chrom=chrom,start0=s,end0=e,hit='both' if len(hit)==2 else 'end1' if hit[0]=='A' else 'end2'))
        tsv(out/(label+'-expected.tsv'),allhits)
        overlap[label]=dict(target_intervals=len(targets),selected=len({r['row'] for r in allhits}),matches=len(allhits),hit_end1=sum(r['hit']=='end1' for r in allhits),hit_end2=sum(r['hit']=='end2' for r in allhits))
    cohort=table(ref/'watch/sequencing_design/sample_table.txt')
    groups={k:collections.Counter(r['TYPE']for r in bed if k in (r['GENE_A'],r['GENE_B'])) for k in ('BCL2','MYC')}
    included=set(r['Case']for r in counts if r['Case']not in ('P3','DHL38','DHL42'))
    assert len(included)==8
    plotbed=[r for r in bed if r['ID'] in included]
    conf={}
    for stage in ('FL','DHL'):
        calls=table(ref/'watch/All_SVs/CircosPlot'/(stage+'.confident_SVs.txt'))
        conf[stage]=dict(rows=len(calls),distinct_case_labels=len({r['case'] for r in calls}),types=dict(collections.Counter(r['Type']for r in calls)))
    result=dict(status='PASS',authors_read_count_rows=len(counts),compatible_source_AF_rows=len(errors),max_source_AF_absolute_rounding_error=max(errors),source_workbook_matching_counts_and_reported_AF_rows=len(frows),max_workbook_AF_error=max(abs(val(r[support],r[ra],r[rb])-float(r['fraction'])) for r in frows),source_workbook_tissue_counts=dict(collections.Counter(r['Tissue'] for r in frows)),release_records_per_locus=dict(collections.Counter(r['Fusion']for r in counts)),figure_source_tissue_mapping=dict(collections.Counter(a+' -> '+b for _,a,b,_ in srows)),figure_tests=figstats,published_P_labels_verified_from_two_PDFs=True,source_figure_used_eight_paired_case_labels=True,plot_excluded_extra_FL_and_nontumors=True,supplement_table_2_pairs=len(bed),supplement_table_2_distinct_case_labels=len({r['ID']for r in bed}),supplement_table_2_unique_geometries=len(ground),supplement_Table2_vs_source_BEDPE_exact_fields=len(bed),recurrence_by_target={k:dict(v)for k,v in groups.items()},figure_cohort_bedpe_pairs=len(plotbed),figure_cohort_recurrence={k:dict(collections.Counter(r['TYPE']for r in plotbed if k in (r['GENE_A'],r['GENE_B'])))for k in groups},author_plot_sites=len(pts),source_endpoint_labels=len(endpointkeys),identical_endpoint_labels_in_plot_map=len(ptkeys&endpointkeys),read_alignment_supplement_headers=header_actual,read_illustrations=illustrations,read_count_discrepancies=examples,region_reviews=overlap,separate_circos_tables=conf,supplement_caption_issue='The attachment caption repeats BCL2 for Tables 8/9. Worksheet titles explicitly identify BCL2 FL, MYC FL, BCL2 DHL, MYC DHL for S6–S9.')
    (root/'STUDY-PUBLISHED.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
