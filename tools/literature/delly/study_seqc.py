"""SEQC2 HCC1395 technical replicates versus published Table S4. Standard library only."""
import argparse, bisect, collections, csv, gzip, hashlib, json, re, zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

def worksheet(path, index):
    with zipfile.ZipFile(path) as z:
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            strings=[''.join(t.text or '' for t in v.findall('.//{*}t')) for v in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        root=ET.fromstring(z.read(f'xl/worksheets/sheet{index}.xml'))
        for row in root.findall('.//{*}sheetData/{*}row'):
            vals=[]
            for cell in row.findall('{*}c'):
                letters=re.match('[A-Z]+',cell.get('r')).group()
                col=0
                for letter in letters:col=26*col+ord(letter)-64
                while len(vals)<col:vals.append('')
                v=cell.find('{*}v')
                if v is not None and v.text is not None: vals[col-1]=strings[int(v.text)] if cell.get('t')=='s' else v.text
                elif cell.get('t')=='inlineStr':vals[col-1]=''.join(t.text or '' for t in cell.findall('.//{*}t'))
            yield vals

def locus(c1,p1,c2,p2,typ):
    if (c2,p2)<(c1,p1):c1,p1,c2,p2=c2,p2,c1,p1
    return (typ,c1,c2,p1,p2)
def truthrows(xlsx):
    rows=iter(worksheet(xlsx,1));header=[s.strip() for s in next(rows)]
    records={}
    for line in rows:
        if len(line)<13 or not line[0]:continue
        r=dict(zip(header,line))
        key=locus(r['Chrom1'],int(r['Pos1']),r['Chrom2'],int(r['Pos2']),r['SV_type'])
        external=sum(int(r['Called by '+s]) for s in ('Pacbio','Nanopore','HiC','10X'))
        assert r['SV_id'] not in records
        records[r['SV_id']]=(key,int(r['Called by Illumina']),external)
    assert len(records)==1788
    return records
def read_vcf(path,processed):
    unique={};counts=collections.Counter();tumor=''
    with gzip.open(path,'rt') as fin,processed.open('w') as out:
        for line in fin:
            if line.startswith('##'):out.write(line);continue
            f=line.rstrip('\n').split('\t')
            if line.startswith('#'):
                assert len(f)==10
                tumor=f[9]
                out.write('\t'.join(f+['NORMAL_UNNAMED'])+'\n')
                continue
            assert len(f)==11
            counts['raw']+=1
            if f[2] in unique:
                assert line==unique[f[2]][0]
                counts['exact_duplicate']+=1;continue
            info=dict((k.split('=',1) if '=' in k else (k,True)) for k in f[7].split(';'))
            assert info['SVMETHOD']=='EMBL.DELLYv0.7.8'
            fields=f[8].split(':');t,n=(dict(zip(fields,s.split(':'))) for s in f[9:])
            assert n['GT']=='0/0'
            typ=info['SVTYPE']
            if typ=='BND' and info['CHR2']!=f[0]:typ='TRA'
            key=locus(f[0],int(f[1]),info['CHR2'],int(info['END']),typ)
            unique[f[2]]=(line,key,t,n,info,f[6])
            counts['genotypes_'+t['GT']+'_'+n['GT']]+=1;counts['filter_'+f[6]]+=1
            out.write(line)
    return unique,counts,tumor
def gates(t,n,info,mode):
    ft='RV' if 'PRECISE' in info else 'DV'
    def count(g):return int(g[ft]) if mode=='delly' else int(g['DV'])+int(g['RV']) if mode=='sum' else int(g[mode.upper()])
    return count(t)>=2 and count(n)<=1 and int(info['MAPQ'])>=15
def match(calls,truth,window):
    blocks=collections.defaultdict(list)
    for tid,(k,_,_) in truth.items():blocks[k[:3]].append((k[3],k[4],tid))
    for b in blocks.values():b.sort()
    adj={}
    for cid,k in calls.items():
        arr=blocks[k[:3]]
        near=arr[bisect.bisect_left(arr,(k[3]-window,-1,'')):bisect.bisect_left(arr,(k[3]+window+1,-1,''))]
        adj[cid]=[v[1] for v in sorted((abs(p-k[3])+abs(q-k[4]),tid) for p,q,tid in near if abs(q-k[4])<=window)]
    assigned={}
    def assign(c,seen):
        for t in adj[c]:
            if t in seen:continue
            seen.add(t)
            if t not in assigned or assign(assigned[t],seen):
                assigned[t]=c;return True
        return False
    for c in sorted(calls,key=lambda c:(len(adj[c]),c)):assign(c,set())
    return assigned
def write_tsv(path,rows):
    with path.open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def main(root):
    refs=root/'refs';out=root/'seqc';out.mkdir(exist_ok=True)
    truth=truthrows(refs/'13059_2022_2816_MOESM4_ESM.xlsx')
    truthsets={'all':truth,'non_Illumina_only':{t:v for t,v in truth.items() if not v[1]},'multi_external':{t:v for t,v in truth.items() if v[2]>=2}}
    counts={};summary=[];byclass=[];measurements=[];named={};source_hash={}
    for path in sorted(refs.glob('tumor.illumina.delly.*.vcf.gz')):
        rep=path.name.split('.')[3];source_hash[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
        rows,c,tumor=read_vcf(path,out/(rep+'.normalized.vcf'));named[rep]=tumor
        counts[rep]=dict(unique=len(rows),**c)
        profiles={'all':{i:r[1] for i,r in rows.items()},'PASS':{i:r[1] for i,r in rows.items() if r[5]=='PASS'}}
        for mode in ('delly','dv','rv','sum'):
            profiles[mode]={i:r[1] for i,r in rows.items() if gates(*r[2:5],mode)}
            profiles[mode+'_PASS']={i:r[1] for i,r in rows.items() if r[5]=='PASS' and gates(*r[2:5],mode)}
            profiles[mode+'_reverse']={i:r[1] for i,r in rows.items() if gates(r[3],r[2],r[4],mode)}
        for profile,v in profiles.items():
            for tol in ([100,500,1000] if profile in ('all','delly','delly_PASS') else [500]):
                for tr,ts in truthsets.items():
                    if tr!='all' and (tol!=500 or profile not in ('all','delly','delly_PASS')):continue
                    hit=match(v,ts,tol)
                    summary.append(dict(replicate=rep,profile=profile,tolerance_bp=tol,truth=tr,calls=len(v),truth_sites=len(ts),matched=len(hit),call_match_fraction=len(hit)/len(v) if v else None,truth_coverage=len(hit)/len(ts)))
                    if tr=='all' and tol==500 and profile in ('all','delly','delly_PASS'):
                        a,b,d=(collections.Counter(k[0] for k in v.values()),collections.Counter(k[0][0] for k in ts.values()),collections.Counter(ts[t][0][0] for t in hit))
                        for cls in sorted(a|b):byclass.append(dict(replicate=rep,profile=profile,svtype=cls,calls=a[cls],truth_sites=b[cls],matched=d[cls]))
    assert len(counts)==11
    for tp,tc in truthsets.items():
        for name in sorted({r['profile'] for r in summary}):
            for tol in [100,500,1000]:
                values=[r for r in summary if r['profile']==name and r['tolerance_bp']==tol and r['truth']==tp]
                if not values:continue
                assert len(values)==11
                def rng(col):
                    x=sorted(v[col] for v in values if v[col] is not None)
                    return dict(min=x[0],median=x[len(x)//2],max=x[-1]) if x else None
                measurements.append(dict(profile=name,truth=tp,tolerance_bp=tol,truth_sites=len(tc),calls=rng('calls'),matched=rng('matched'),call_match_fraction=rng('call_match_fraction'),truth_coverage=rng('truth_coverage')))
    write_tsv(out/'scores.tsv',summary);write_tsv(out/'by-class.tsv',byclass)
    (out/'tumor-names.json').write_text(json.dumps(named))
    result=dict(status='PASS',raw_call_version='DELLY 0.7.8',sources=source_hash,table_s4_truth=len(truth),truth_by_type=dict(collections.Counter(k[0][0] for k in truth.values())),truth_subsets={k:len(v) for k,v in truthsets.items()},replicate_counts=counts,profiles=measurements,assumption='The original VCF header names the first genotype only. The matched normal is assigned column 2 explicitly. Duplicates are removed only after verifying identical full rows. The three support+mapping-quality gates omit the unmeasured P042 normal-panel gate.',matching='Maximum-cardinality one-to-one matching by SV class and chromosome pair; both inclusive breakpoints must meet tolerance. Complex BND and single interchromosomal translocation are kept separate. Source truth includes calls supported by Illumina.')
    (root/'STUDY-SEQC2.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
