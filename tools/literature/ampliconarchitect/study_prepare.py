"""Prepare the observational P011 pediatric cohort and P042 released breakpoint data privately."""
import argparse
import ast
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile

PANELS={'h':'SJMB032351_D2_amplicon1','i':'SJNBL191_R_amplicon1'}
CLASSES=['BFB','Complex-non-cyclic','Linear','ecDNA']
PAPER=[(23,5134),(84,28422),(56,18040),(134,28682)]


def write_tsv(path, header, rows):
    with path.open('x',newline='') as handle:
        w=csv.writer(handle,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def repeats(refs, out):
    counts=Counter()
    with gzip.open(refs/'hg38-rmsk.txt.gz','rt') as source, out.open('x') as dst:
        for line in source:
            r=line.rstrip('\n').split('\t')
            if r[11]=='Simple_repeat' and re.fullmatch(r'\((?:(?:AT)+|(?:TA)+)\)n',r[10]):
                counts[r[10]]+=1
                dst.write('\t'.join(r[5:8])+'\n')
    assert sum(counts.values())==85759
    return dict(counts)


def pediatric(refs, root, bedtools):
    archive=refs/'Pediatric-2025.tar.gz'
    assert sha256(archive.read_bytes()).hexdigest()=='83019639aaafcf552b6ba430f720b54fb4c2558ffcbc6372ca0f4d3c9abfc2e2'
    image_dir=root/'candidate-plots'
    image_dir.mkdir()
    panel_dir=root/'paper-amplicons'
    panel_dir.mkdir()
    graph_rows=[]; summaries=set(); prefix_to_features=defaultdict(set)
    with tarfile.open(archive) as tar:
        raw=tar.extractfile('results/aggregated_results.csv').read().decode()
        rows=list(csv.DictReader(io.StringIO(raw)))
    for row in rows:
        if row['Classification']!='ecDNA':continue
        genes={s.strip("'") for s in ast.literal_eval(row['All genes'])}
        base=row['Feature ID'].rsplit('_',2)[0]
        if 'MYCN' in genes or {'MYC','KAT6A','RUNX1T1'}.issubset(genes):
            prefix_to_features[base].add(row['Feature ID'])
    with tarfile.open(archive,'r|gz') as tar:
        for item in tar:
            name=Path(item.name).name
            if not item.isfile() or name.startswith('._'):continue
            match=re.match(r'^(.+_amplicon\d+)(?:\.|_)',name)
            base=match[1] if match else None
            if base in prefix_to_features and name.endswith('.png'):
                (image_dir/name).write_bytes(tar.extractfile(item).read())
            elif base in PANELS.values() and not name.endswith('.png'):
                (panel_dir/name).write_bytes(tar.extractfile(item).read())
            if not name.endswith('_SV_summary.tsv'):continue
            summaries.add(name)
            # A selected panel file was already consumed from the stream.
            data=(panel_dir/name).read_bytes() if base in PANELS.values() else tar.extractfile(item).read()
            for row in csv.DictReader(io.StringIO(data.decode()),delimiter='\t'):
                graph_rows.append((name,row['features'],row['chrom1'],int(row['pos1']),row['chrom2'],int(row['pos2'])))
    assert len(graph_rows)==17075 and len(summaries)==1145
    assert all((panel_dir/(name+'_graph.txt')).exists() and (image_dir/(name+'.png')).exists() for name in PANELS.values())
    repeat_file=root/'hg38-ta-at.bed'
    repeat_counts=repeats(refs,repeat_file)
    control={}
    for offset in [0,-1]:
        intervals=root/f'all-endpoints-offset{offset}.bed'
        with intervals.open('x') as fp:
            for i,(_,group,c1,p1,c2,p2) in enumerate(graph_rows):
                for end,(chrom,pos) in enumerate([(c1,p1),(c2,p2)]):
                    start=pos+offset
                    assert start>=0
                    fp.write(f'{chrom}\t{start}\t{start+1}\t{i}\t{end}\n')
        hits=subprocess.check_output([str(bedtools),'intersect','-a',str(intervals),'-b',str(repeat_file),'-c'],text=True)
        rows=[int(l.split('\t')[-1]) for l in hits.splitlines()]
        assert len(rows)==2*len(graph_rows)
        by=defaultdict(Counter)
        for i,(_file,group,*_) in enumerate(graph_rows):
            left,right=rows[2*i:2*i+2]
            by[group].update(total=1, left=int(left>0), right=int(right>0),
                             either=int(left>0 or right>0),both=int(left>0 and right>0))
        control[str(offset)]=dict(by)
    assert subprocess.check_output([str(bedtools),'--version'],text=True).strip()=='bedtools v2.31.1'
    return dict(project_id='6784325a381889591999656e',project_date='2025-01-21',AA_version_in_project_record=None,
                AC_version='1.1.3',aggregate_feature_rows=len(raw.splitlines())-1,
                subset_scope='All released SV summaries; primary-sample whitelist unavailable.',
                SV_summary_files=len(summaries),all_SV_rows=len(graph_rows),
                included_unambiguous_named_class_rows=sum(v['total'] for k,v in control['0'].items() if k in CLASSES),
                subsets_by_feature_and_offset=control,repeat_classes=repeat_counts,
                candidate_amplicons=len(prefix_to_features),candidate_source_pngs=len(list(image_dir.glob('*.png'))))


def breast(refs,root,rscript):
    chromsizes={w[0]:int(w[1]) for w in (line.split() for line in (refs/'hg38.chrom.sizes').read_text().splitlines())}
    arr=[]
    for rn in read_tsv(refs/'P042-df_focal.tsv'):
        chrom,first,last=re.fullmatch(r'([^:]+):(\d+)-(\d+)',rn['segment']).groups()
        arr.append((chrom,int(first),int(last)))
    assert len(arr)==10
    # The repository provides ten df_focal rows, with ten genuine tiles before cohort-wide filtering.
    write_tsv(root/'example-tiles.tsv',['chr','start','end'],arr)
    genome=[('chr'+c,b,min(b+4999999,chromsizes['chr'+c])) for c in list(map(str,range(1,23)))+['X']
            for b in range(1,chromsizes['chr'+c]+1,5000000)]
    write_tsv(root/'all-tiles.tsv',['chr','start','end'],genome)
    edges=read_tsv(refs/'P042-df_ecdna.tsv')
    script=(refs/'P042-focal_amplifications.R').read_text().splitlines()
    body='\n'.join(script[96:99])
    assert 'pos1 >= as.numeric(x[2]) & pos1 < as.numeric(x[3])' in body and 'n=n1+n2' in body
    # Run the authors' three original function-body statements with their dplyr/tibble semantics.
    oracle=('suppressPackageStartupMessages(library(dplyr));library(tibble);args<-commandArgs(TRUE);'
            'df_ecdna<-read.delim(args[1]);tiles<-read.delim(args[2]);'
            'answer<-lapply(seq_len(nrow(tiles)),function(i){x<-unlist(tiles[i,]);get<-function(x){'+body+
            '};y<-get(x);v<-df_ecdna; y$n1<-length(unique(v$tumor_id[v$chrom1==x[1] & v$pos1>=as.numeric(x[2]) & v$pos1<as.numeric(x[3])])) ;'
            'y$n2<-length(unique(v$tumor_id[v$chrom2==x[1] & v$pos2>=as.numeric(x[2]) & v$pos2<as.numeric(x[3])])) ; y});'
            'z<-do.call(rbind,answer);stopifnot(all(z$n==z$n1+z$n2));write.table(z,args[3],sep="\t",quote=FALSE,row.names=FALSE)')
    outcomes={}
    for name in ['example','all']:
        target=root/(name+'-original.tsv')
        subprocess.run([str(rscript),'--vanilla','-e',oracle,str(refs/'P042-df_ecdna.tsv'),str(root/(name+'-tiles.tsv')),str(target)],check=True)
        rr=read_tsv(target)
        outcomes[name]=dict(tiles=len(rr),positive_tiles=sum(int(x['n'])>0 for x in rr),
                            summed_endpoint_counts=sum(int(x['n']) for x in rr))
    return dict(released_edges=len(edges),tumours=len({x['tumor_id'] for x in edges}),author_R_oracles=outcomes,
                cohort_positive_reported=387,cohort_total_reported=1364,full_gene_or_cohort_labels_released=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refs',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--bedtools',type=Path,default=Path('/usr/bin/bedtools'))
    parser.add_argument('--rscript',type=Path,default=Path('/usr/bin/Rscript'))
    a=parser.parse_args()
    a.out.mkdir(mode=0o700)
    chip=pediatric(a.refs,a.out,a.bedtools)
    br=breast(a.refs,a.out,a.rscript)
    write_tsv(a.out/'fig5g-source.tsv',['group','overlap','total'],[('ecDNA',134,28682),('other',163,51596)])
    rs='a<-prop.test(c(134,163),c(28682,51596),alternative="two.sided",correct=TRUE);cat(sprintf("%.17g\t%.17g",a$statistic,a$p.value))'
    x,pval=map(float,subprocess.check_output([str(a.rscript),'--vanilla','-e',rs],text=True).strip().split('\t'))
    assert round(pval,6)==0.000892
    rec=dict(P011=dict(pediatric_control=chip,published_counts=dict(zip(CLASSES,[dict(overlap=x,total=y) for x,y in PAPER])),
                     original_R_chisquare=x,original_R_p=pval,reported_p=0.000892),P042=br)
    (a.out/'original-aggregate.json').write_text(json.dumps(rec,indent=2)+'\n')


if __name__=='__main__':main()
