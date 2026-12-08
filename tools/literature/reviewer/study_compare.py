"""Compare the original SVG and release metrics, and every native XG event, with independent reads of P179-style control outputs."""
import argparse, collections, csv, json, re, subprocess
from pathlib import Path
from xml.etree import ElementTree as E
from study_control import table
from study_package import JAR
from study_restore import sha

def graph(bam,native):
    fields={'M':'matched_bases','X':'mismatched_bases','I':'inserted_bases','D':'deleted_bases','S':'softclipped_bases'}
    nodes=collections.defaultdict(collections.Counter);events=0;records=0
    report=(native/'events.tsv').open()
    it=iter(csv.DictReader(report,delimiter='\t'))
    for record,line in enumerate(subprocess.check_output(['samtools','view',bam],text=True).splitlines(),1):
        f=line.split('\t');flag=int(f[1]);mate='1' if flag&64 else '2' if flag&128 else '0';read=f[9]
        tags=[x[5:] for x in f[11:] if x.startswith('XG:Z:')];assert len(tags)==1
        locus,start,cig=tags[0].split(',');assert locus=='ZFHX3'
        seen=collections.Counter();q=0;records+=1
        for node,ops in re.findall(r'(\d+)\[([^\]]+)\]',cig):
            n=nodes[node];offset=int(start) if not seen else 0
            if node not in seen:n['reads']+=1
            seen[node]+=1;n['visits']+=1
            for length,op in re.findall(r'(\d+)([MXIDS])',ops):
                ll=int(length);n[fields[op]]+=ll
                if op!='M':
                    obs=next(it);query=read[q:q+ll] if op!='D' else '.'
                    expect=[str(record),f[0],mate,node,str(seen[node]),str(offset),str(q),op,length,query]
                    assert list(obs.values())==expect,(str(bam),expect[:1],op)
                    events+=1
                if op!='D':q+=ll
                if op in ('M','X','D'):offset+=ll
        assert q==len(read)
    assert next(it,None)is None;report.close()
    for r in table(native/'nodes.tsv'):
        n=nodes.pop(r['node'])
        assert all(int(r[k])==n[k]for k in r if k!='node')
    assert not nodes
    return records,events

def per_base(svg,rows):
    root=E.parse(svg).getroot();rects=[x for x in root if x.tag.endswith('}rect')]
    glyph={(int(e.get('x')),int(e.get('y'))):e.text for e in root if e.tag.endswith('}text')}
    colors={'url(#OrangeWhiteOrange)':'#fc8d62','url(#GreenWhiteGreen)':'#66c2a5'}
    bands=collections.defaultdict(lambda: collections.defaultdict(set))
    for r in rects:
        color=r.get('fill')
        if color in colors:bands[int(r.get('y'))][colors[color]].update(range(int(r.get('x'))+5,int(r.get('x'))+int(r.get('width')),10))
    positions={}
    for h,y in enumerate(sorted(bands),1):
        ymax=sorted(bands)[h]-10 if h<len(bands) else 1e8
        for b,(color,coords) in enumerate(sorted(bands[y].items(),key=lambda x:min(x[1])),1):
            offset={x:i for i,x in enumerate(sorted(coords))}
            for x,ix in offset.items():positions[(h,b,ix)]=collections.Counter()
            for rect in rects:
                ry=int(rect.get('y'));rx=int(rect.get('x'));width=int(rect.get('width'));fill=rect.get('fill')
                if ry<=y or ry>=ymax or fill not in (color,'#cdcdcd'):continue
                for x in range(rx+5,rx+width,10):
                    if x not in offset:continue
                    q=positions[(h,b,offset[x])]
                    if fill==color:q['unique_matches' if rect.get('opacity')=='1' else 'ambiguous_matches']+=1
                    else:
                        g=glyph.get((x,ry+5));q['gray_bases']+=1;q['gray_'+(g if g in ('A','C','G','T')else 'other')]+=1
    keys=['unique_matches','ambiguous_matches','gray_bases','gray_A','gray_C','gray_G','gray_T','gray_other']
    for r in rows:
        p=positions.pop(tuple(int(r[k]) for k in ['haplotype','repeat_index','repeat_offset0']))
        assert all(p[k]==int(r[k])for k in keys),(str(svg),r['haplotype'],r['repeat_offset0'])
    assert not positions

def main(root,jar):
    root=root.resolve();jar=jar.resolve();assert sha(jar)==JAR
    cohort=json.loads((root/'private-control.json').read_bytes());checks={}
    for design in ['direct','split']:
        c=collections.Counter();worst=0
        for s,subject in cohort.items():
            direct=root/design/s;dest=root/'package'/design/s
            for ext in ('ZFHX3.svg','phasing.tsv','metrics.tsv'):
                assert (direct/('pileup.'+ext)).read_bytes()==(dest/'original/original'/('plot.'+ext)).read_bytes()
                c['identical_'+ext]+=1
            metrics=table(direct/'pileup.metrics.tsv');a=table(dest/'pileup-summary/alleles.tsv');ps=table(dest/'pileup-summary/positions.tsv')
            per_base(direct/'pileup.ZFHX3.svg',ps)
            c['independent_position_field_comparisons']+=len(ps)*8
            assert len(metrics)==(1 if design=='direct' else 2)
            for row in a:
                j=int(row['haplotype'])-1;b=int(row['repeat_index'])-1;n=int(row['copies'])
                m=metrics[b];assert int(m['Genotype'].split('/')[j])==n
                depth=float(m['AlleleDepth'].split('/')[j]);e=abs(depth-float(row['matched_depth']));assert e<=.005000001;worst=max(worst,e)
                pos=[p for p in ps if p['haplotype']==row['haplotype'] and p['repeat_index']==row['repeat_index']]
                assert len(pos)==3*n and [int(p['repeat_offset0'])for p in pos]==list(range(len(pos)))
                if design=='direct':
                    expected=subject['read_T_counts'][j];actual={str(1+i//3):int(z['gray_T']) for i,z in enumerate(pos)if i%3==2 and int(z['gray_T'])>0}
                    assert actual==expected,(s,j,actual,expected)
                    c['independent_T_position_agreement']+=len(pos)//3
                c['position_rows']+=len(pos);c['allele_metrics']+=1
            records,events=graph(direct/'sorted.bam',dest/'graph-evidence');c['graph_records']+=records;c['exact_nonmatch_events']+=events;c['profiles']+=1
        checks[design]=dict(c,max_depth_difference_vs_original_source_two_decimals=worst)
    report=dict(status='PASS',jar_sha256=JAR,comparisons=checks,scope='Bytewise comparison of every historical pileup SVG, metrics TSV and phasing TSV. Native counts/depth for every haplotype repeat block, independent per-codon T mismatch counts for the unforced model and native XG events/node totals from samtools extraction of the original graph tags. Read names and evidence remain private.')
    (root/'STUDY-PACKAGE.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('jar',type=Path);a=p.parse_args();main(a.root,a.jar)
