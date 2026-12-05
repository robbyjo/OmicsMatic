"""Prepare P153 Figure 1d and P227 Figure 5F track inputs from the public original references."""
import argparse
import csv,gzip,re,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('work',type=Path,help='Working directory with original/ restored public references')
root=parser.parse_args().work.resolve()
src=root/'original'
out=root/'tracks'
samples=['merged','MK_E_prog','Erythroblast','Normoblast','HSC','G_M_prog']
def attrs(value):
    return dict(re.findall(r'(\S+) "([^"]*)"', value))
def gtf(file):
    with gzip.open(src/file,'rt') as f:
        for line in f:
            if not line.startswith('#'): yield line.rstrip('\n').split('\t')
def table(path,head,rows):
    with path.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head.split());w.writerows(rows)
def scores(sample):
    name='pairs.E2G.scE2G_multiome.res.'+sample+'.tsv.gz'
    with gzip.open(src/name,'rb') as f:
        header=next(f).decode().strip().split('\t'); all_rows=[]
        for line in f:
            if b'\tSPTA1\t' not in line:continue
            d=dict(zip(header,line.decode().rstrip('\n').split('\t')))
            if d['TargetGene']=='SPTA1' and d['class']!='promoter' and d['E2G.Score.qnorm'] not in ('','NA','NaN') and float(d['E2G.Score.qnorm'])>=0.177:
                all_rows.append(d)
    if not all_rows:return sample,0
    path=out/'p153'/(sample+'.tsv')
    anchor=int((out/'p153/gene_tss.txt').read_text())
    strand=(out/'p153/gene_strand.txt').read_text().strip()
    table(path,'chrom start end chrom2 start2 end2 score strand strand2',((d['chr'],d['start'],d['end'],d['chr'],anchor,anchor,d['E2G.Score.qnorm'],'*',strand) for d in all_rows))
    return sample,len(all_rows)
if __name__=='__main__':
    out.mkdir()
    (out/'p153').mkdir(); (out/'p227').mkdir()
    panel=out/'p153'; chrom='chr1'; bounds=(158605000,158702000)
    allowed={r.split('\t')[6] for r in (src/'CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed').read_text().splitlines()[1:]}
    g=[];anchor=None
    for r in gtf('gencode.v43.basic.annotation.gtf.gz'):
        if r[0]!=chrom or int(r[3])>bounds[1] or int(r[4])<bounds[0]:continue
        a=attrs(r[8])
        if r[2]=='gene' and a['gene_name']=='SPTA1':
            anchor=int(r[3] if r[6]=='+' else r[4]); anchor_strand=r[6]
        if r[2]=='exon' and a['gene_id'].split('.')[0] in allowed:
            g.append([r[0],r[3],r[4],r[6],a['gene_id'],a['transcript_id'],a['exon_id'],a['gene_name'],a['gene_type']])
    assert anchor and g
    (panel/'gene_tss.txt').write_text(str(anchor)+'\n')
    (panel/'gene_strand.txt').write_text(anchor_strand+'\n')
    table(panel/'genes.tsv','chrom start end strand gene transcript exon symbol feature',g)
    with ProcessPoolExecutor(6) as pool: stats=dict(pool.map(scores,samples))
    table(panel/'tracks.tsv','name kind file',[('Genome','axis',''),('Genes','gene','genes.tsv')]+[(s,'p153-links',s+'.tsv') for s in samples if stats[s]])
    case=out/'p227';fp='gencode.v31.annotation.gtf.gz';sv_start,sv_end=125966617,125980782
    records=[r for r in gtf(fp) if r[0]=='chr3' and r[2]=='gene']
    target,=[r for r in records if attrs(r[8]).get('gene_id','').split('.')[0]=='ENSG00000114547']
    lo,hi=sv_start-7500,int(target[4])+7500
    ids={attrs(r[8])['gene_id'] for r in records if int(r[3])<=hi and int(r[4])>=lo}
    with (case/'original.gtf').open('w') as h:
        for r in gtf(fp):
            if r[0]=='chr3' and attrs(r[8]).get('gene_id') in ids:h.write('\t'.join(r)+'\n')
    table(case/'sv.tsv','chrom start end id strand',[('chr3',sv_start,sv_end,'Inversion','*')])
    table(case/'highlights.tsv','chrom start end',[('chr3',sv_start,sv_end)])
    (case/'window.txt').write_text(f'{lo}\t{hi}\n')
    table(case/'tracks.tsv','name kind file',[('Genome','axis',''),('SV','annotation','sv.tsv'),('Transcripts','gene','genes.tsv')])
    (out/'private-input-check.json').write_text(json.dumps(dict(samples=stats,original_gene_exons=len(g),present=sorted(ids),window=[lo,hi])))
