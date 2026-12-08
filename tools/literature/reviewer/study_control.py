"""Evaluate rendered ZFHX3 interruption support and same-donor HPRC assembly agreement."""
import argparse,collections,csv,hashlib,json,re,tarfile
from pathlib import Path
from xml.etree import ElementTree as E
from study_restore import OLD,ARCH,INV,sha

def table(p):
    with p.open()as f:return list(csv.DictReader(f,delimiter='\t'))

def truth(root):
    archive=OLD/'p179-expansionhunter-study.tar.gz';invfile=OLD/'inventory.json'
    assert sha(archive)==ARCH and sha(invfile)==INV
    inv=json.loads(invfile.read_bytes());names={'refs/HPRC-P179-block.maf','refs/trackDb.hprc90way.ra','refs/HPRC-method.json'}
    with tarfile.open(archive,'r|gz')as f:
        for e in f:
            if e.name in names:
                p=root/e.name;p.write_bytes(f.extractfile(e).read());assert sha(p)==inv[e.name][1]
    refs=root/'refs';prior=json.loads((refs/'HPRC-alleles.json').read_bytes())
    block=(refs/'HPRC-P179-block.maf').read_bytes();method=json.loads((refs/'HPRC-method.json').read_bytes())
    assert hashlib.sha256(block).hexdigest()==method['sha256']
    labels=dict(re.findall(rb'(GCA_[0-9]+\.[0-9]+)="([^"]+)"',(refs/'trackDb.hprc90way.ra').read_bytes()))
    data={};bad=set()
    for part in re.findall(rb'(?m)^a [^\n]*\n(?:(?:s|e|i|q) [^\n]*\n)+',block):
        for line in part.splitlines():
            if not line.startswith(b's '):continue
            _,key,start,length,strand,size,alignment=line.split()
            if key in data and (strand,size,int(start))!=data[key][:3]:bad.add(key)
            data[key]=(strand,size,int(start)+int(length),data.get(key,[None]*3+[b''])[3]+alignment)
    ref=data[b'hg38.chr16'][3].upper();x=method['reference_start'];ind=[i for i,b in enumerate(ref)if b!=45]
    a=ind[72787694-x-1]+1;c=ind[72787757-x];alleles={}
    for k,(_,_,_,alignment)in data.items():
        m=re.fullmatch(rb'(GCA_[0-9]+\.[0-9]+)\..+',k)
        if not m or k in bad:continue
        label=labels.get(m[1],b'').decode()
        if label not in prior or len(alignment)!=len(ref):continue
        seq=alignment.upper()[a:c].replace(b'-',b'')
        if len(seq)!=3*prior[label]['units']:continue
        sense=seq.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
        assert collections.Counter(sense[i:i+3].decode()for i in range(0,len(seq),3))==prior[label]['codons']
        alleles[label]=(len(seq)//3,tuple(i//3+1 for i in range(0,len(seq),3)if seq[i:i+3]==b'ACT'))
    return alleles

def visible(svg):
    elems=E.parse(svg).getroot();bands=collections.defaultdict(list)
    for e in elems:
        if e.tag.endswith('}rect')and e.get('fill')=='url(#OrangeWhiteOrange)':bands[int(e.get('y'))].append(int(e.get('x')))
    output=[];raw=[]
    for j,y in enumerate(sorted(bands)):
        ymax=sorted(bands)[j+1]-10 if j+1<len(bands)else 1e8;x0=min(bands[y]);n=len(bands[y]);t=collections.Counter()
        for e in elems:
            if not e.tag.endswith('}text') or e.text!='T':continue
            x,yy=int(e.get('x')),int(e.get('y'));off=(x-x0-5)//10
            if y+18<yy<ymax and 0<=off<n*3 and off%3==2:t[off//3+1]+=1
        positions=tuple(k for k,v in t.items()if v==max(t.values()))
        output.append((n,positions,max(t.values(),default=0)));raw.append(dict(t))
    assert len(output)==2
    return output,raw

def match(a,b):return sum((collections.Counter(a)&collections.Counter(b)).values())
def main(root):
    root=root.resolve();panel=json.loads((root/'panel/selection.json').read_bytes());alleles=truth(root);co=collections.Counter();detail={}
    for s in panel:
        single=root/'direct'/s;split=root/'split'/s;v,support=visible(single/'pileup.ZFHX3.svg')
        lengths=[n for n,p,k in v];calls=json.loads((root/'panel'/s/'original.json').read_bytes())['LocusResults']['ZFHX3']['Variants']['ZFHX3']
        assert sorted(lengths)==sorted(map(int,calls['Genotype'].split('/')))
        dip=table(split/'pileup.phasing.tsv')[0]['Diplotype'];blocks=[]
        for d in dip.split('/'):
            m=re.fullmatch(r'\(LF\)\(RCC\)\{(\d+)\}\(ACT\)\(RCC\)\{(\d+)\}\(RF\)',d);assert m,d
            blocks.append((int(m[1]),int(m[2])))
        forced=[(a+b+1,(a+1,))for a,b in blocks]
        co['same_total_lengths_across_designs']+=sorted(lengths)==sorted(n for n,_ in forced)
        co['unforced_haplotypes_with_T_signal']+=sum(k>0 for n,p,k in v)
        co['unforced_unique_peak_at_least_two_T']+=sum(k>=2 and len(p)==1 for n,p,k in v)
        expected=[alleles[k]for k in (s+'.pat',s+'.mat')if k in alleles]
        if len(expected)==2:
            co['matched_donors']+=1;co['assembly_alleles_with_ACT']+=sum(len(pos)==1 for n,pos in expected)
            for label,vals in [('unforced',[(n,tuple(p) if len(p)==1 else ())for n,p,k in v]),('forced',forced)]:
                bylen=match([n for n,_ in vals],[n for n,_ in expected]);joint=match(vals,expected)
                co[label+'_allele_lengths_match']+=bylen;co[label+'_diploid_lengths_match']+=bylen==2
                co[label+'_allele_length_and_ACT_position_match']+=joint;co[label+'_diploid_lengths_and_positions_match']+=joint==2
        detail[s]=dict(simple=v,split=blocks,read_T_counts=support,assembly=expected)
    assert len(detail)==91 and co['matched_donors']==39
    (root/'private-control.json').write_text(json.dumps(detail,indent=2)+'\n')
    result=dict(status='PASS',version='0.2.7',public_controls=91,original_single_graph_runs=91,original_reconstructed_fixed_interruption_graph_runs=91,observations=dict(co),method='Count T read glyphs on codon base 3 (positive genomic strand) within each unforced RCC panel. A unique maximum designates a candidate interruption position; a tie or absence remains unresolved. A T alone does not establish an ACT codon. Fixed graph localizes its obligatory ACT by the left-block length. Independently aligned HPRC genomic sequence establishes complete ACTs. Compare unordered diploid multisets of (length, 1-based genomic ACT position).')
    shifts=[]
    for d in detail.values():
        first=sorted(n for n,p,k in d['simple']);second=sorted(l+r+1 for l,r in d['split'])
        if first!=second:shifts.append(dict(unforced=first,fixed_interruption=second,matched_assembly_alleles=len(d['assembly'])))
    result['discordant_public_control_designs']=sorted(shifts,key=lambda d:d['unforced'])
    (root/'STUDY-CONTROLS.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);main(a.parse_args().root)
