"""Run and compare seven published-study commands, preserving individual graphs and rows privately."""
import argparse
from collections import Counter
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

from study_prepare import PANELS,read_tsv


def vertex(value):
    m=re.fullmatch(r'(.+):(-?\d+)([-+])',value)
    if not m:raise ValueError('Invalid AA breakpoint')
    return m.groups()


def graph_check(graph,cycles,sv,inspect,overlap,bed,bedtools):
    sequence=[];edges=[]
    for line in graph.read_text().splitlines():
        f=line.split('\t')
        if f[0]=='sequence':
            a,b=vertex(f[1]),vertex(f[2])
            sequence.append((a[0],a[1],b[1],a[2],b[2],*f[3:]))
        elif f[0] in ('source','concordant','discordant'):
            a,b=(vertex(v) for v in f[1].split('->'))
            others=(f[2:]+['']*4)[:4]
            edges.append((f[0],*a,*b,*others))
    seq_cols='chrom from_pos to_pos from_strand to_strand copy_count average_coverage reported_size reads_mapped'.split()
    adj_cols='type from_chrom from_pos from_strand to_chrom to_pos to_strand copy_count read_pairs homology_size homology_sequence'.split()
    def projected(path,cols):
        return [tuple(row[k] for k in cols) for row in read_tsv(path)]
    assert projected(inspect/'sequence-edges.tsv',seq_cols)==sequence
    assert projected(inspect/'breakpoint-edges.tsv',adj_cols)==edges
    regions={'Interval':[],'Segment':[]};walks=[]
    for line in cycles.read_text().splitlines():
        f=line.split()
        if f and f[0] in regions:regions[f[0]].append(tuple(f[1:5]))
        if line.startswith('Cycle='):
            item=dict(x.split('=',1) for x in line.split(';'))
            walks.append((item['Cycle'],item['Copy_count'],item['Segments'].split(',')))
    for name,tbl,idcol in [('Interval','intervals.tsv','interval_id'),('Segment','segments.tsv','segment_id')]:
        assert projected(inspect/tbl,[idcol,'chrom','start','end'])==regions[name]
    steps=read_tsv(inspect/'walk-steps.tsv');actual=read_tsv(inspect/'walks.tsv')
    assert len(actual)==len(walks)
    byseg={r[0]:r[1:] for r in regions['Segment']}
    for (wid,copy,inputs),row in zip(walks,actual):
        w=[r for r in steps if r['walk_id']==wid]
        assert [r['segment_id']+r['strand'] for r in w]==inputs
        bases=0
        for s in w:
            if s['segment_id']=='0':continue
            chrom,left,right=byseg[s['segment_id']]
            enter,leave=(left,right) if s['strand']=='+' else (right,left)
            assert (s['chrom'],s['entry_pos'],s['exit_pos'])==(chrom,enter,leave)
            bases+=int(right)-int(left)+1
        assert row['walk_id']==wid and row['copy_count']==copy and int(row['length_bp'])==bases
        assert row['topology']==('open' if any(x[:-1]=='0' for x in inputs) else 'closed')
    eligible=[(i,e) for i,e in enumerate(edges,1) if e[0]=='discordant']
    lines=''.join(f'{e[k]}\t{e[k+1]}\t{int(e[k+1])+1}\n' for _,e in eligible for k in [1,4])
    hits=subprocess.check_output([str(bedtools),'intersect','-a','stdin','-b',str(bed),'-c'],input=lines,text=True)
    counts=[int(row.split('\t')[-1]) for row in hits.splitlines()];out=read_tsv(overlap/'junction-overlaps.tsv')
    assert len(out)==len(eligible) and len(counts)==2*len(out)
    for k,((idx,e),row) in enumerate(zip(eligible,out)):
        assert int(row['edge_id'])==idx and tuple(row[h] for h in adj_cols[:7])==e[:7]
        l,r=counts[2*k:2*k+2]
        assert (int(row['from_repeat_hits']),int(row['to_repeat_hits']))==(l,r)
        assert row['either_end']==str(bool(l or r)).lower() and row['both_ends']==str(bool(l and r)).lower()
    # Independent cross-check with the classifier's original annotated SV file, allowing either endpoint first.
    def canon(a,b):return tuple(sorted([a,b]))
    original=Counter(canon((e[1],e[2]),(e[4],e[5])) for _,e in eligible)
    cls=Counter(canon((r['chrom1'],r['pos1']),(r['chrom2'],r['pos2'])) for r in read_tsv(sv))
    return dict(graph_and_cycles_exact=True,bedtools_all_ends_equal=True,sequence_records=len(sequence),
                breakpoint_records=len(edges),interval_records=len(regions['Interval']),segment_records=len(regions['Segment']),
                walks=len(walks),signed_walk_steps=len(steps),tested_discordant_junctions=len(out),
                overlap_either_end=sum(z['either_end']=='true' for z in out),overlap_both_ends=sum(z['both_ends']=='true' for z in out),
                annotated_SV_junctions=sum(cls.values()),coordinate_pairs_in_both=sum((cls&original).values()),
                source_only_annotation_rows=sum((cls-original).values()),source_only_graph_rows=sum((original-cls).values()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['refs','prepared','figure-results','jar','out']:p.add_argument('--'+n,required=True,type=Path)
    p.add_argument('--bedtools',type=Path,default=Path('/usr/bin/bedtools'))
    a=p.parse_args();a.out.mkdir(mode=0o700)
    result=json.loads((a.prepared/'original-aggregate.json').read_bytes())
    figs=json.loads(a.figure_results.read_bytes())
    def run(name,args):
        dest=a.out/name
        subprocess.run(['java','-jar',str(a.jar),'ampliconarchitect']+list(map(str,args))+['--out',str(dest)],check=True)
        return dest
    panels={}
    for k,prefix in PANELS.items():
        folder=a.prepared/'paper-amplicons'
        graph=folder/(prefix+'_graph.txt');cyc=folder/(prefix+'_cycles.txt')
        x=run(k+'-graph',['inspect','--graph',graph,'--cycles',cyc])
        y=run(k+'-overlap',['junction-overlap','--graph',graph,'--repeats',a.prepared/'hg38-ta-at.bed'])
        rec=graph_check(graph,cyc,folder/(prefix+'_SV_summary.tsv'),x,y,a.prepared/'hg38-ta-at.bed',a.bedtools)
        panels[k]=dict(**rec,plotted_source_match=figs['P011'][k])
    result['P011']['panels']=panels
    g=run('fig5g',['compare-overlap','--counts',a.prepared/'fig5g-source.tsv'])
    s=read_tsv(g/'comparison.tsv')[0];chisq=float(s['chi_square']);pval=float(s['p_value'])
    assert abs(chisq-result['P011']['original_R_chisquare'])<1e-10 and abs(pval-result['P011']['original_R_p'])<1e-12
    assert round(pval,6)==result['P011']['reported_p']
    result['P011'].update(packaged_chisquare=chisq,packaged_p=pval)
    tests={}
    for layout in ['example','all']:
        x=run(layout+'-bins',['endpoint-bins','--edges',a.refs/'P042-df_ecdna.tsv','--tiles',a.prepared/(layout+'-tiles.tsv')])
        observed=read_tsv(x/'endpoint-bins.tsv');expected=read_tsv(a.prepared/(layout+'-original.tsv'))
        cols=['start','end','n1','n2','n']
        assert len(expected)==len(observed) and all(v['chr']==w['chrom'] and all(Decimal(v[c])==Decimal(w[c]) for c in cols)
                   for v,w in zip(observed,expected))
        tests[layout]=dict(rows=len(observed),all_rows_match=True)
    result['P042'].update(packaged_tiling=tests,figure4c=figs['P042'])
    rec=dict(schema_version=1,status='PASS',jar_sha256=sha256(a.jar.read_bytes()).hexdigest(),
             packaged_commands_passed=7,**result)
    (a.out/'STUDY-COMPARISON.json').write_text(json.dumps(rec,indent=2)+'\n')


if __name__=='__main__':main()
