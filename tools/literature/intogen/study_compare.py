"""Compare the packaged lookup with the complete public driver and cohort rows and both published figures."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile

from openpyxl import load_workbook

MANUSCRIPT_CRC = {'BCL9L','CDH1','SMAD3','SOX9','TBX3','TCF7L2'}
DATES = {'2020':'20200201', '2023':'20230531', '2024':'20240920'}


def member(path, predicate):
    with zipfile.ZipFile(path) as archive:
        names = [n for n in archive.namelist() if predicate(n.split('/')[-1])]
        if len(names) != 1:
            raise ValueError(f'Expected one matching table in {path.name}, found {names}')
        return archive.read(names[0]).decode('utf-8-sig').splitlines()


def tsv(lines):
    return list(csv.DictReader(lines, delimiter='\t', quoting=csv.QUOTE_NONE))


def extract_figure(pdf, poppler, cairo, private):
    xml = subprocess.check_output([poppler,'-f','3','-l','3','-bbox',str(pdf),'-'])
    words = [(float(x.get('xMin')),float(x.get('yMin')),x.text) for x in ET.fromstring(xml).iter()
             if x.tag.endswith('}word')]
    genes = sorted((x,t) for x,y,t in words if 108 < x < 447 and 117 < y < 118)
    counts = sorted((x,int(t)) for x,y,t in words if 108 < x < 447 and 342 < y < 343 and t.isdecimal())
    assert len(genes) == len(counts) == len(dict(genes)) == 41 and len({g for _,g in genes}) == 41
    # Printed integers and corresponding rotated labels share the same x centre to under 3 points.
    assert all(abs(gx-cx) < 3 for (gx,_),(cx,_) in zip(genes,counts))
    ticks = {int(t):y for x,y,t in words if 97 < x < 105 and y < 117 and t in {'0','100','200','300','400'}}
    assert len(ticks)==5
    scale = (ticks[0]-ticks[400])/400
    assert all(abs(ticks[t]-ticks[0]+t*scale)<0.001 for t in ticks)
    svg = private/'figure1.svg'
    subprocess.run([cairo,'-f','3','-l','3','-svg',str(pdf),str(svg)],check=True)
    def numbers(text):
        return list(map(float,re.findall(r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?',text)))
    bars, tick_y, blue_x = [], [], []
    for e in ET.parse(svg).iter():
        fill = e.get('fill')
        if not e.tag.endswith('}path') or fill not in {'none','rgb(35.68573%, 35.68573%, 36.862183%)','rgb(0%, 68.235779%, 93.725586%)'}:
            continue
        vertices = numbers(e.get('d'))
        matrix = numbers(e.get('transform','')) or [1,0,0,1,0,0]
        a,b,c,d,tx,ty = matrix
        if b!=0 or c!=0:
            continue
        x = [a*n+tx for n in vertices[::2]]
        y = [d*n+ty for n in vertices[1::2]]
        if fill=='none':
            if len(x)==2 and abs(min(x)-110.02)<0.1 and abs(max(x)-112.41)<0.1 and 50<min(y)<116 and max(y)-min(y)<0.015:
                tick_y.append(sum(y)/2)
        elif fill=='rgb(0%, 68.235779%, 93.725586%)':
            if 110<min(x)<max(x)<449 and 329<min(y)<331 and 338<max(y)<339:
                blue_x.append((min(x)+max(x))/2)
        else:
            bars.append(((min(x)+max(x))/2,max(y)-min(y)))
    assert len(bars)==41 and len(tick_y)==5
    axis_scale=(max(tick_y)-min(tick_y))/400
    assert abs(axis_scale-scale)<0.001 and all(abs(y-(min(tick_y)+i*100*axis_scale))<0.01 for i,y in enumerate(sorted(tick_y)))
    measured = {g:value/axis_scale for (_,g),(_,value) in zip(genes,sorted(bars))}
    truth = {'RREB1':26,'BCL11B':23,'RAF1':5,'SPECC1':5}
    checked = {g:dict(paper=n,chart=round(measured[g],3),integer_from_chart=round(measured[g])) for g,n in truth.items()}
    assert all(abs(measured[g]-n)<0.1 for g,n in truth.items())
    positions = [(x,g) for (_,g),(x,_) in zip(genes,sorted(bars))]
    marked = [min(positions,key=lambda p:abs(p[0]-x)) for x in sorted(blue_x)]
    assert all(abs(x-px)<0.1 for x,(px,_) in zip(sorted(blue_x),marked)) and {g for _,g in marked}==set(truth)
    return {g:count for (_,g),(_,count) in zip(genes,counts)}, checked, [g for _,g in marked]


def source_cohorts(workbook):
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        rows = list(book['ST11'].values)
    finally:
        book.close()
    assert rows[2][0] == 'Cohort' and rows[2][3] == 'Sample size'
    result = {r[0]:r[3] for r in rows[3:] if r[0]}
    assert len(result) == 14
    return result


def lookup(args, private, label, version, driver, cohorts, query, column, flags):
    output = private / label
    command = [args.java,'-jar',str(args.jar),'intogen','lookup','--release',version,'--drivers',str(driver),
               '--cohorts',str(cohorts),'--genes',str(query),'--gene-column',column,'--out',str(output)]
    for key,value in flags.items():
        command.extend(['--'+key,value])
    run = subprocess.run(command, capture_output=True, text=True)
    (private/(label+'.log')).write_text(run.stdout+run.stderr)
    if run.returncode:
        raise ValueError(f'{label} failed ({run.returncode}); inspect its log and WARNINGS.md')
    sample_lines = member(cohorts,lambda name:name=='cohorts.tsv')
    cohort_key = 'CANCER_TYPE' if version=='2020' else 'CANCER'
    wanted = flags['cohort'].split(',') if 'cohort' in flags else None
    meta = [(line,row) for line,row in zip(sample_lines[1:],tsv(sample_lines))
            if (wanted is None or row['COHORT'] in wanted) and
            ('cancer-type' not in flags or row[cohort_key]==flags['cancer-type'])]
    selection = {r['COHORT']:int(r['SAMPLES']) for _,r in meta}
    raw = member(driver,lambda name:name=='Compendium_Cancer_Genes.tsv')
    genes = [r[column] for r in tsv(query.read_text(encoding='utf-8-sig').splitlines())]
    gene_set = set(genes)
    subset = [(line,row) for line,row in zip(raw[1:],tsv(raw)) if row['COHORT'] in selection]
    hits = [(line,row) for line,row in subset if row['SYMBOL'] in gene_set]
    assert (output/'drivers.tsv').read_text().splitlines() == [raw[0]]+[line for line,_ in hits]
    assert (output/'cohorts.tsv').read_text().splitlines() == [sample_lines[0]]+[line for line,_ in meta]
    summary = tsv((output/'gene-evidence.tsv').read_text().splitlines())
    assert [r['gene'] for r in summary] == genes
    counts = {}
    for row in summary:
        key = row['gene']
        src = [r for _,r in hits if r['SYMBOL']==key]
        sets = {s['COHORT'] for s in src}
        def split(v):
            return set(v.split(',')) if v else set()
        assert int(row['driver_rows']) == len(src) and int(row['distinct_cohorts']) == len(sets)
        assert split(row['cohorts']) == sets and split(row['roles']) == {s['ROLE'] for s in src}
        assert split(row['cancer_types']) == {s['CANCER_TYPE'] for s in src}
        assert split(row['methods']) == {m for s in src for m in s['METHODS'].split(',')}
        counts[key] = len(sets)
    info = dict(case=label, release=version, filters=flags, command_exit=run.returncode, source_driver_rows=len(raw)-1,
                source_cohort_rows=len(sample_lines)-1, all_cohort_driver_rows=len(subset), selected_driver_rows=len(hits),
                query_rows=len(genes), positive_genes=sum(n>0 for n in counts.values()),
                all_selected_driver_and_cohort_fields_equal=True, all_query_evidence_equal=True, selected_cohorts=len(meta))
    return info, counts, selection


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--references', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path, help='New private study directory')
    parser.add_argument('--jar', required=True, type=Path)
    parser.add_argument('--pdftotext', default='pdftotext')
    parser.add_argument('--pdftocairo', default='pdftocairo')
    parser.add_argument('--java', default='java')
    args = parser.parse_args()
    refs, private = args.references.resolve(), args.out.resolve()
    args.jar = args.jar.resolve()
    private.mkdir(mode=0o700,parents=True,exist_ok=False)
    figure,bars,blue = extract_figure(refs/'P042-main.pdf',args.pdftotext,args.pdftocairo,private)
    external = source_cohorts(refs/'P042-tables.xlsx')
    query = private/'figure1-genes.tsv'
    query.write_text('gene\n'+'\n'.join(figure)+'\n')
    p042 = []
    for version in ['2023','2024']:
        date = DATES[version]
        info,calls,sizes = lookup(args,private,'P042-'+version,version,refs/f'IntOGen-Drivers-{date}.zip',
            refs/f'IntOGen-Cohorts-{date}.zip',query,'gene',{'cohort':','.join(external)})
        delta = {g:{'figure':count,'archive':calls[g]} for g,count in figure.items() if count!=calls[g]}
        info.update(published_driver_genes=len(figure), exact_figure_values=len(figure)-len(delta),
                    figure_differences=delta, missing_named_cohorts=sorted(set(external)-set(sizes)),
                    published_sample_sizes_matched=sum(sizes.get(c)==n for c,n in external.items()))
        p042.append(info)
    assert p042[0]['selected_cohorts']==13 and p042[0]['exact_figure_values']==14
    assert p042[1]['selected_cohorts']==p042[1]['published_sample_sizes_matched']==14 and p042[1]['exact_figure_values']==41
    p169 = []
    for prefix in ['', 'legacy-']:
        driver = refs/(prefix+'IntOGen-Drivers-20200201.zip')
        cohorts = refs/'IntOGen-Cohorts-20200201.zip'
        uf = tsv(member(driver,lambda n:n.lower().startswith('unfiltered') and n.endswith('.tsv')))
        for name,flags in [('all-COREAD',{'cancer-type':'COREAD'}),('TCGA-only',{'cohort':'TCGA_WXS_COADREAD'}),
                           ('literal-COADREAD',{'cancer-type':'COADREAD'})]:
            entry,actual,sizes = lookup(args,private,'P169-'+prefix+name,'2020',driver,cohorts,
                                        refs/'P169-figure4.txt','genename',flags)
            positive = {g for g,n in actual.items() if n}
            assert len(actual)==208 and MANUSCRIPT_CRC.issubset(actual)
            assert positive==(set() if not sizes else MANUSCRIPT_CRC-{'CDH1'})
            entry.update(published_colorectal_drivers=sorted(MANUSCRIPT_CRC),reproduced=sorted(positive),
                         reported_but_absent=sorted(MANUSCRIPT_CRC-positive),additional_genes=sorted(positive-MANUSCRIPT_CRC),
                         unfiltered_CDH1_records_in_selected_cohorts=sum(x['SYMBOL']=='CDH1' and x['COHORT'] in sizes for x in uf))
            p169.append(entry)
    report = dict(status='PASS', jar_sha256=sha256(args.jar.read_bytes()).hexdigest(), schema_version=1,
                  P042=dict(cases=p042, primary_affected_cases_text_vs_figure=bars,
                            published_zero_external_cohorts=[g for g,n in figure.items() if n==0],
                            nominated_novel=blue, primary_seven_method_refit='SKIPPED_MISSING_STUDY_INPUTS'),
                  P169=dict(cases=p169, full_reported_overlap_reproduced=False))
    (private/'STUDY-COMPARISON.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__ == '__main__':
    main()
