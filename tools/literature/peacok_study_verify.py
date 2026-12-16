"""Recheck published phenotype counts, model selection, original R output and the Figure 2b vector plot."""
from pathlib import Path
import argparse, collections, csv, hashlib, json, math, subprocess
import pymupdf


def rows(path):
    with path.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(jar,cmd,out,**inputs):
    args=['java','-jar',str(jar),'peacok',cmd]
    for name,value in inputs.items():
        args.extend(['--'+name,str(value)])
    subprocess.run(args+['--out',str(out),'--no-config','--no-log'],check=True,stdout=subprocess.DEVNULL)


def figure(refs,vals):
    if digest(refs/'PMC11387196.1.pdf')!=PDF_SHA:
        raise ValueError("Unexpected R003 PDF")
    doc=pymupdf.open(refs/'PMC11387196.1.pdf')
    page=doc[3]
    genes={r['gene'] for r in vals}
    label_words=[w for w in page.get_text('words') if 100<w[0]<135 and 269<w[1]<442 and w[4] in genes]
    assert len(label_words)==len(genes)==21
    draws=page.get_drawings()
    points=[d['rect'] for d in draws if d['type']=='fs' and len(d['items'])==4 and
            140<d['rect'].x0<406 and 270<d['rect'].y0<441 and 2.8<d['rect'].width<3.1 and 2.8<d['rect'].height<3.1]
    assert len(points)==21
    ticks=sorted(d['rect'].x0 for d in draws if 170<d['rect'].x0<380 and d['rect'].width<.02 and
                 abs(d['rect'].y0-443.1)<.1 and abs(d['rect'].y1-446.4)<.1)
    assert len(ticks)==5
    def recover(x):return (x-ticks[2])/((ticks[-1]-ticks[0])/2)
    errors=[0.,0.,0.];report=[];within=[0,0,0]
    shown=[w[4] for w in sorted(label_words,key=lambda w:-w[1])]
    assert shown==[r['gene'] for r in vals]
    for r in vals:
        w=next(w for w in label_words if w[4]==r['gene'])
        point=min(points,key=lambda b:abs((b.y0+b.y1)/2-(w[1]+w[3])/2))
        y=(point.y0+point.y1)/2
        bars=[d['rect'] for d in draws if d['type']=='s' and len(d['items'])==1 and d['rect'].height<.01
              and abs(d['rect'].y0-y)<.035 and d['rect'].x0>141 and d['rect'].x1<406 and d['rect'].width>1.]
        assert len(bars)==1,(r['gene'],bars)
        measured=tuple(recover(x) for x in [(point.x0+point.x1)/2,bars[0].x0,bars[0].x1])
        for i,k in enumerate(['beta','lower','upper']):
            delta=abs(measured[i]-float(r[k]));errors[i]=max(errors[i],delta);within[i]+=int(delta<=.005)
        report.append(dict(gene=r['gene'],model=r['model'],beta=measured[0],lower=measured[1],upper=measured[2]))
    return dict(physical_pdf_page=4,genes_and_order_matching=21,max_abs_effect_and_endpoint_differences=errors,
                x_ticks_pdf_points=ticks,within_0_005_effect_lower_upper=within,figure_estimands=report)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ('refs','jar','out','r_script'):cli.add_argument('--'+arg.replace('_','-'),type=Path,required=True)
    cli.add_argument('--sha256',required=True);args=cli.parse_args()
    if digest(args.jar)!=args.sha256:raise ValueError("Unexpected JAR")
    refs=args.refs;out=args.out;out.mkdir(parents=True,exist_ok=False)
    rdir=out/'original-R'
    subprocess.run(['Rscript','--vanilla',str(args.r_script),str(refs),str(rdir)],check=True)
    index_file=refs/'S1_phenotypes.tsv'
    source=rows(index_file);index={r['phenotype']:r for r in source};assert len(source)==len(index)
    res=dict(jar_sha256=args.sha256,nominal_100_100=[r['phenotype'] for r in source if r['cases_count']==r['controls_count']=='100'],
             indexed_types=dict(collections.Counter(r['type'] for r in source)),contingencies={})
    for label in ('S4_binary_variant_level','S14_binary_CNV_gene_level','S18_binary_CNVPTV_gene_level'):
        table=refs/(label+'.tsv');dest=out/label
        run(args.jar,'phenotype-index',dest,input=index_file,counts=table)
        seen=rows(dest/'phenotypes.tsv');assert len(seen)==len(source)
        for got,original in zip(seen,source):
            assert all(got[k]==v for k,v in original.items())
            is100=original['cases_count']==original['controls_count']=='100'
            assert got['literal_100_100']==str(is100).lower()
            want='NA' if is100 or original['type']!='binary' else str(int(original['cases_count'])+int(original['controls_count']))
            assert got['dictionary_binary_total']==want
        verified=rows(dest/'contingencies.tsv');originals=rows(table);assert len(verified)==len(originals)
        tally=collections.Counter()
        for got,orig in zip(verified,originals):
            k=orig['phenotype'];t=index[k];ff,ft,tf,tt=(int(orig[v]) for v in ('FF','FT','TF','TT'))
            measures=[tf+tt,ff+ft,ft+tt,ff+tf,ff+ft+tf+tt]
            assert t['type']=='binary' and got['dictionary_status']=='matched'
            assert [int(got[v]) for v in ('analysis_cases','analysis_controls','analysis_carriers','analysis_noncarriers','analysis_total')]==measures
            assert all(got[v]=='match' for v in ('reported_carriers_check','reported_cases_check'))
            comparison='literal_100_100' if t['cases_count']==t['controls_count']=='100' else ('same' if [int(t[v]) for v in ('cases_count','controls_count')]==measures[:2] else 'different')
            assert got['dictionary_margin_comparison']==comparison
            tally[comparison]+=1
        res['contingencies'][label]=dict(rows=len(originals),distinct_phenotypes=len({r['phenotype'] for r in originals}),
                exact_catalog_joins=len(verified),matching_numeric_margins=len(verified)*5,dictionary_margins=dict(tally))
    st=refs/'ST10 Collapsing.tsv';dest=out/'R003'
    run(args.jar,'select-burdens',dest,input=st)
    for n in ('released-best','figure2-reconstruction'):
        stock=rows(rdir/(n+'.tsv'));output=rows(dest/(n+'.tsv'));assert len(stock)==len(output)
        for a,b in zip(stock,output):
            assert all(a[k]==b[k] for k in ('gene','phenotype','model'))
            assert all(math.isclose(float(a[k]),float(b[k]),rel_tol=2e-14) for k in ('p','carriers','beta','lower','upper'))
            assert (a['somatic']=='1')==(b['somatic']=='true')
    data=rows(st);pc1={(r['Gene'],r['Model']):r for r in data if r['Phenotype']=='PC1'}
    pc2={(r['Gene'],r['Model']):r for r in data if r['Phenotype']=='PC2'}
    best=rows(dest/'best.tsv');models=rows(dest/'models.tsv')
    expected={}
    for k,d in pc1.items():
        if d['Somatic']=='1' or float(d['P'])>1e-8 or k in pc2 and float(pc2[k]['P'])<=1e-8:continue
        expected.setdefault(k[0],[]).append((float(d['P']),k[1]))
    keys={(g,v) for g,scores in expected.items() for p,v in scores if p==min(x for x,y in scores)}
    assert keys=={(r['gene'],r['model']) for r in best}
    plotted=rows(dest/'figure2-reconstruction.tsv')
    exwas=rows(refs/'ST7 ExWAS.tsv');excluded={r['Genotype'] for r in exwas if r['Phenotype']=='PC2' and float(r['P'])<=1e-8}
    kept=[r for r in exwas if r['Phenotype']=='PC1' and float(r['P'])<=1e-8 and r['Somatic']=='0' and r['Genotype'] not in excluded]
    res['R003']=dict(table10_rows=len(data),pc1=len(pc1),pc2=len(pc2),pc1_genes=len({k[0] for k in pc1}),
               somatic_pc1_genes=sorted({g for (g,m),row in pc1.items() if row['Somatic']=='1'}),
               methods_statuses=dict(collections.Counter(r['status'] for r in models)),best_genes=len(expected),
               released_best_gene_phenotype_pairs=len(rows(dest/'released-best.tsv')),figure=figure(refs,plotted),
               prose_gene_count=20,table7=dict(rows=len(exwas),retained_variants=len({r['Genotype'] for r in kept}),retained_genes=len({r['Gene Name'] for r in kept})))
    (out/'study.json').write_text(json.dumps(res,indent=2)+'\n')


PDF_SHA='1ff9ece97a0508682d3c4a087f1b95b3ea6b99a4fbcaf37c15f43f1dc6de8144'
if __name__=='__main__':main()
