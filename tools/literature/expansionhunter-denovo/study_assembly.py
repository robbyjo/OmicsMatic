"""Read the public FGF14 HPRC locus independently of short-read EHdn counts."""
import argparse, collections, hashlib, json, re
from pathlib import Path
from urllib.request import Request,urlopen
MAF='https://hgdownload.soe.ucsc.edu/gbdb/hg38/hprc/cactus90way/chr13.maf'
LABELS='https://raw.githubusercontent.com/ucscGenomeBrowser/kent/85c13aa7f060fc28a602ad4bc49bae817317bea0/src/hg/makeDb/trackDb/human/hg38/trackDb.hprc90way.ra'
CAT='https://raw.githubusercontent.com/dashnowlab/STRchive/fc170ec35586a8d9a75ff5147a8adcc62b96ae15/data/catalogs/STRchive-disease-loci.hg38.expansionhunter.json'
LEFT,RIGHT=102161574,102161726
def get(a,b):
    with urlopen(Request(MAF,headers={'Range':f'bytes={a}-{b}'}),timeout=120) as resp:
        v=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',resp.headers['Content-Range'])
        assert resp.status==206 and int(v[1])==a
        return resp.read(),int(v[3])
def main(root):
    root=root.resolve();ref=root/'refs';ref.mkdir(exist_ok=True)
    lab=urlopen(LABELS).read();(ref/'HPRC-labels.ra').write_bytes(lab)
    mapping=dict(re.findall(rb'(GCA_[0-9]+\.[0-9]+)="([^"]+)"',lab))
    cats=ref/'STRchive.hg38.json'
    if not cats.exists():cats.write_bytes(urlopen(CAT).read())
    locus=next(r for r in json.loads(cats.read_bytes())if r['LocusId']=='SCA27B_FGF14');assert locus['ReferenceRegion']==f'chr13:{LEFT}-{RIGHT}'
    rx=rb'(?m)^s +hg38\.chr13 +(\d+) +(\d+) +\+ +\d+ +'
    lo=0;hi=get(0,0)[1]-1
    while hi-lo>524288:
        mid=(hi+lo)//2
        for width in (524288,2097152,8388608):
            b,size=get(mid,mid+width-1);m=list(re.finditer(rx,b))
            if m:break
        assert m
        if int(m[0][1])<=LEFT<int(m[-1][1])+int(m[-1][2]):lo=mid;hi=mid+len(b)-1;break
        if int(m[0][1])>LEFT:hi=mid
        else:lo=mid+m[0].start()
    offset=max(0,lo-524288);b,size=get(offset,hi+524288);parts=[]
    for m in re.finditer(rb'(?m)^a [^\n]*\n(?:(?:s|i|e|q) [^\n]*\n)+',b):
        t=re.search(rx,m[0])
        if t and int(t[1])<RIGHT+20 and int(t[1])+int(t[2])>LEFT-20:parts.append((m[0],offset+m.start(),offset+m.end()-1,int(t[1]),int(t[1])+int(t[2])))
    assert parts and parts[0][3]<=LEFT-20 and parts[-1][4]>=RIGHT+20 and all(a[4]==v[3]for a,v in zip(parts,parts[1:]))
    source=get(parts[0][1],parts[-1][2])[0];(ref/'HPRC-FGF14.maf').write_bytes(source)
    mm=[]
    for block,*_ in parts:
        m={};duplicate=set()
        for l in block.splitlines():
            if l.startswith(b's '):
                f=l.split()
                if f[1]in m:duplicate.add(f[1])
                m[f[1]]=f
        mm.append({k:v for k,v in m.items()if k not in duplicate})
    rseq=b''.join(m[b'hg38.chr13'][6]for m in mm).upper();ind=[i for i,v in enumerate(rseq)if v!=45];off=parts[0][3]
    i,j=ind[LEFT-off-1]+1,ind[RIGHT-off];flanks=ind[LEFT-off-5:LEFT-off]+ind[RIGHT-off:RIGHT-off+5]
    d={};omitted=collections.Counter()
    for k in set.intersection(*(set(m)for m in mm)):
        rr=[m[k]for m in mm]
        if any(x[4]!=y[4]or x[5]!=y[5]or int(x[2])+int(x[3])!=int(y[2])for x,y in zip(rr,rr[1:])):omitted['discontinuous']+=1;continue
        p=re.match(rb'(GCA_\d+\.\d+)\.',k)
        if not p or p[1]not in mapping:continue
        name=mapping[p[1]].decode();s=b''.join(x[6]for x in rr).upper()
        if any(s[v]!=rseq[v]for v in flanks):omitted['mismatched_five_bp_flanks']+=1;continue
        allele=s[i:j].replace(b'-',b'')
        if set(allele)-set(b'ACGT'):omitted['ambiguous_bases']+=1;continue
        trips=(b'AAG',b'AGA',b'GAA',b'CTT',b'TCT',b'TTC');maxunits=max((len(w[0])//3 for t in trips for w in re.finditer(b'(?:'+t+b')+',allele)),default=0)
        assert name not in d;d[name]=dict(bp=len(allele),longest_pure_units=maxunits)
    (ref/'FGF14-haplotypes.json').write_text(json.dumps(d,sort_keys=True))
    panels=json.loads((root/'panel/selection.json').read_text())
    matched={n:[d[n+'.pat'],d[n+'.mat']]for n in panels if n+'.pat'in d and n+'.mat'in d}
    print('matched',len(matched),'unit ranges',sorted(max(h['longest_pure_units']for h in hs)for hs in matched.values()),flush=True)
    report=dict(status='PASS',reference=MAF,source_bytes=size,retrieved_bytes=len(source),byte_start=parts[0][1],byte_end=parts[-1][2],source_SHA256=hashlib.sha256(source).hexdigest(),blocks=len(parts),catalog=CAT,catalog_sha256=hashlib.sha256(cats.read_bytes()).hexdigest(),interval=locus['ReferenceRegion'],variant=locus['LocusStructure'],label_source=LABELS,label_SHA256=hashlib.sha256(lab).hexdigest(),donor_alleles=len(d),exact_flanks_bp=5,omitted=dict(omitted),panel_matched_donors=len(matched))
    (root/'STUDY-ASSEMBLY.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
