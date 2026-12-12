from pathlib import Path
import csv,sys,json
from study_prepare import source_rows
def check(stage):
    human=json.loads((stage/'samples.json').read_bytes())
    ranges={r['accession']:r for r in json.loads((stage/'ranges.json').read_bytes())}
    reports=[]
    for idx in ('IJ356','IJ375'):
        sample=next(s for s in human if s['sample']==idx)
        chrom='chr21';record=ranges[sample['pairs']]['parts'][chrom]
        anchors=set()
        for line in (stage/'reference-inputs'/chrom/'physical-peaks.bed').read_text().splitlines():
            c,a,b=line.split('\t');assert c==chrom
            anchors.update(range(int(a)//2000,(int(b)-1)//2000+1))
        total=short=usable=0
        for line in source_rows(stage/'ranges'/sample['pairs']/record['filename'],record):
            row=line.split(b'\t');x,y=sorted((int(row[2])-1,int(row[4])-1));total+=1
            short+=y-x<1000
            left,right=x//2000,y//2000
            usable+= (y-x>=1000 and 0<right-left<=1000 and bool({left,right}&anchors))
        file=stage/'full-depth'/idx/'all-counts.tsv'
        results=list(csv.DictReader(file.open(),delimiter='\t'))
        cpp=next(i for i in results if i['chrom']==chrom)
        assert (total,short,usable)==tuple(int(cpp[k]) for k in ('all','short_lt1000','eligible_2kb_and_xor'))
        reports.append(dict(sample=idx,chromosome=chrom,all=total,short=short,eligible=usable,independent_python_matches_cpp=True))
    return reports
if __name__=='__main__':
    path=Path(sys.argv[1])
    (path/'independent-depth-counts.json').write_text(json.dumps(check(path),indent=2)+'\n')
