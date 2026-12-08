"""Find the public HPRC GRCh38 Cactus alignment block covering the complete P179 locus by bounded HTTP Range reads."""
import argparse,gzip,hashlib,json,re
from pathlib import Path
from urllib.request import Request,urlopen
MAF='https://hgdownload.soe.ucsc.edu/gbdb/hg38/hprc/cactus90way/chr16.maf'
RA='https://raw.githubusercontent.com/ucscGenomeBrowser/kent/85c13aa7f060fc28a602ad4bc49bae817317bea0/src/hg/makeDb/trackDb/human/hg38/trackDb.hprc90way.ra'
LEFT,RIGHT=72787694,72787757
def download(url):return urlopen(Request(url,headers={'User-Agent':'Public repeat-study verification'}),timeout=80).read()
def get(left,right):
    with urlopen(Request(MAF,headers={'Range':f'bytes={left}-{right}'}),timeout=80) as res:
        m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',res.headers['Content-Range'])
        assert res.status==206 and int(m[1])==left and int(m[2])<=right
        return res.read(),int(m[3])
def block_tag(buf):
    return list(re.finditer(rb'(?m)^s +hg38\.chr16 +([0-9]+) +([0-9]+) +\+ +[0-9]+ +',buf))
def main(root):
    refs=root/'refs';refs.mkdir(exist_ok=True)
    low=0;high=get(0,0)[1]-1;fetches=1;read=1
    while high-low>524288:
        mid=(low+high)//2;buf,n=get(mid,mid+524287);read+=len(buf);fetches+=1
        m=block_tag(buf)
        if not m:raise ValueError('No reference block; increase probe size')
        p=int(m[0][1]);pos=mid+m[0].start()
        if p<=LEFT<int(m[-1][1])+int(m[-1][2]):low=mid;high=mid+len(buf)-1;break
        if p>LEFT:high=mid
        else:low=pos
    start=max(0,low-524288);buf,n=get(start,high+524288);read+=len(buf);fetches+=1
    parts=[]
    for m in re.finditer(rb'(?m)^a [^\n]*\n(?:(?:s|i|e|q) [^\n]*\n)+',buf):
        b=m[0];found=block_tag(b)
        if len(found)!=1:continue
        x=int(found[0][1]);y=x+int(found[0][2])
        if x<RIGHT+20 and y>LEFT-20:parts.append((b,start+m.start(),start+m.end()-1,x,y))
    parts.sort(key=lambda k:k[3])
    assert parts and parts[0][3]<=LEFT-20 and parts[-1][4]>=RIGHT+20
    assert all(v[4]==w[3] for v,w in zip(parts,parts[1:]))
    offset=parts[0][1];last=parts[-1][2];b=get(offset,last)[0]
    for block,st,en,_,_ in parts:assert b[st-offset:en-offset+1]==block
    x,y=parts[0][3],parts[-1][4]
    (refs/'HPRC-P179-block.maf').write_bytes(b)
    labels=download(RA);(refs/'trackDb.hprc90way.ra').write_bytes(labels)
    mapping=dict(re.findall(rb'(GCA_[0-9]+\.[0-9]+)="([^"]+)"',labels));assert len(mapping)>=80
    maps=[];bad=set()
    for block,*_ in parts:
        lookup={}
        for line in block.splitlines():
            if not line.startswith(b's '):continue
            f=line.split();key=f[1]
            if key in lookup:bad.add(key)
            lookup[key]=f
        maps.append(lookup)
    all_accessions=set.union(*map(set,maps));shared=set.intersection(*map(set,maps))-bad
    lines=[];fragmented=[]
    for key in sorted(shared):
        blocks=[m[key] for m in maps]
        if any(v[4]!=w[4] or v[5]!=w[5] or int(v[2])+int(v[3])!=int(w[2]) for v,w in zip(blocks,blocks[1:])):
            fragmented.append(key);continue
        f=blocks[0][:];f[6]=b''.join(p[6] for p in blocks);lines.append(f)
    reference=next(l for l in lines if l[1]==b'hg38.chr16')
    raw=reference[6].upper();ind=[i for i,a in enumerate(raw)if a!=ord('-')]
    # Include all alignment columns between the last fixed left and first fixed right flanking bases.
    a=ind[LEFT-x-1]+1;c=ind[RIGHT-x];assert raw[a:c].replace(b'-',b'').__len__()==63
    view={};excluded=[];observed=[]
    for l in lines:
        name=l[1].decode();base=re.fullmatch(r'(GCA_[0-9]+\.[0-9]+)\..+',name)
        label=mapping.get(base[1].encode(),b'?').decode() if base else name
        seq=l[6].upper();assert len(seq)==len(raw)
        left_col=ind[LEFT-x-5:LEFT-x];right_col=ind[RIGHT-x:RIGHT-x+5]
        allele=seq[a:c].replace(b'-',b'')
        reason=None
        if any(seq[i]!=raw[i] for i in left_col+right_col):reason='different_flank_anchor'
        elif not allele or len(allele)%3:reason='nontriplet_or_empty'
        elif set(allele)-set(b'ACGT'):reason='ambiguous_bases'
        if reason:excluded.append(dict(label=label,reason=reason));continue
        sense=allele.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
        counts={m.decode():sum(sense[i:i+3]==m for i in range(0,len(sense),3))for m in set(sense[i:i+3]for i in range(0,len(sense),3))}
        observed.append(dict(label=label,units=len(sense)//3,codons=counts));view.setdefault(label,[]).append(observed[-1])
    truth={k:v[0] for k,v in view.items() if len(v)==1}
    (refs/'HPRC-alleles.json').write_text(json.dumps(truth))
    (refs/'HPRC-method.json').write_text(json.dumps(dict(url=MAF,range_start=offset,range_end=last,total_source_bytes=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),downloaded_search_bytes=read,search_ranges=fetches,alignment_blocks=len(parts),source_contigs_in_union=len(all_accessions),source_contigs_in_all_blocks=len(shared),discontinuous_haplotypes=len(fragmented),retrieved_contig_rows=len(lines),eligible_distinct_labels=len(truth),duplicate_eligible_labels=sum(len(v)>1 for v in view.values()),excluded=excluded,reference_start=x,reference_end=y,p179_left=LEFT,p179_right=RIGHT,label_source=RA,label_sha256=hashlib.sha256(labels).hexdigest()),indent=2))
    assert 'hg38.chr16' in truth
    print(len(lines),len(truth),truth['hg38.chr16'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
