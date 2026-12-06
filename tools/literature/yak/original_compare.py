"""Compare original Yak output against normal OmicsMatic entry points on a public human trio and technical controls."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import gzip
import hashlib
import json
from pathlib import Path
import random
import struct
import subprocess

import numpy as np


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(2<<20),b""):h.update(b)
    return h.hexdigest()


def encoded_counts(paths):
    """Validate and compare all serialized 64-bit hash/count pairs within each bucket."""
    with ExitStack() as stack:
        files=[stack.enter_context(x.open("rb")) for x in paths]
        headers=[f.read(16) for f in files]
        if len(set(headers))!=1 or headers[0][:4]!=b"YAK\2":raise ValueError("Database header mismatch")
        k,p,bits=struct.unpack("<III",headers[0][4:])
        if bits!=10 or p<10 or p>30:raise ValueError("Unsupported database prefix/counter")
        counts=np.zeros(1024,dtype=np.int64)
        for _ in range(1<<p):
            arrays=[]
            for f in files:
                capacity,size=struct.unpack("<II",f.read(8))
                if size>capacity:raise ValueError("Truncated upstream bucket")
                row=np.frombuffer(f.read(8*size),dtype="<u8")
                if len(row)!=size:raise ValueError("Truncated upstream values")
                arr=np.sort(row)
                if len(arr)>1 and np.any((arr[1:]>>10)==(arr[:-1]>>10)):raise ValueError("Repeated hash key")
                arrays.append(arr)
            if not all(np.array_equal(arrays[0],b) for b in arrays[1:]):raise ValueError("Original, adapter and native hash/count maps differ")
            counts+=np.bincount((arrays[0]&1023).astype(np.int64),minlength=1024)
        if counts[0] or any(f.read(1) for f in files):raise ValueError("Invalid zero count or trailing bytes")
    return dict(distinct=int(counts.sum()),observations=int(counts@np.arange(1024)),saturated=int(counts[-1]),
                all_keys_and_counts_equal=True,prefix_bits=p,stored_counter_bits=bits)


def write_fasta(p,entries):
    with p.open("x") as f:
        for name,dna in entries:f.write(">"+name+"\n"+dna+"\n")


def fixtures(root):
    d=root/"fixture";d.mkdir()
    gen=random.Random(540013)
    def seq(n):return ''.join(gen.choices("ACGT",k=n))
    f,m,unknown,common=[seq(220) for _ in range(4)]
    rc=lambda v:v.translate(str.maketrans("ACGT","TGCA"))[::-1]
    for label,unique in [('pat',f),('mat',m)]:
        records=[('r'+str(i),unique) for i in range(8)]+[('shared'+str(i),common) for i in range(6)]+[('reverse',rc(unique)),('lower',unique.lower()),('ambiguous',unique[:43]+'NNRY'+unique[45:]),('singleton',seq(110)),('saturate',('C' if label=='pat' else 'A')*1200)]
        write_fasta(d/(label+".fa"),records)
    write_fasta(d/"recount.fa",[('private'+str(i),f) for i in range(4)]+[('common',common)]+[('absent'+str(i),unknown) for i in range(8)])
    write_fasta(d/"empty.fa",[('empty',unknown+"NNN")])
    write_fasta(d/"one.fa",[('one',f[:32])])
    write_fasta(d/"mixed.fa",[('both',f+'N'+m+'N'+f[:62]),('reverse',rc(m[:160])),('zero',unknown[:110]),('one',f[:32]),('ambiguous',f[:31]+'nnry'+m.lower())])
    return d


def command(args,log,stdout=None):
    with log.open("wb") as err:
        if stdout is None:
            run=subprocess.run(list(map(str,args)),stdout=err,stderr=err)
        else:
            with stdout.open("wb") as out:run=subprocess.run(list(map(str,args)),stdout=out,stderr=err)
    if run.returncode:raise RuntimeError(f"{args[1:3]} exit {run.returncode}, "+log.read_text(errors="replace")[-1500:])


def report(path):
    bytype=Counter()
    totals={};calculated=dict(W=[0,0],H=[0,0],N=[0,0])
    content=path.read_bytes()
    sections={}
    for line in content.decode().splitlines():
        t=line.split("\t");code=t[0];bytype[code]+=1
        sections.setdefault(code,[]).append(line)
        if code=="S":
            a,b,aa,ab,ba,bb,len_seq=map(int,t[2:])
            calculated["N"][0]+=a;calculated["N"][1]+=b
            if a+b>=2:
                calculated["W"][0]+=ab+ba;calculated["W"][1]+=aa+ab+ba+bb
                calculated["H"][0]+=min(a,b);calculated["H"][1]+=a+b
        if code in ("W","H","N"):totals[code]=[int(t[1]),int(t[2]),t[3]]
    if set(totals)!={"W","H","N"} or any(totals[k][:2]!=v for k,v in calculated.items()):raise ValueError("Original summary does not add up to its per-sequence records")
    if set(bytype)-set("CSEFWHN"):raise ValueError("Unknown trioeval line")
    return content,bytype,totals,sections


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workspace",type=Path,required=True);p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--runtime",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();w=a.workspace.resolve();jar=a.jar.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    fx=fixtures(out);bio=w/"stage/biological"
    executables={v:a.runtime/v/"bin/yak" for v in ("r56","r66")}
    java=["java","-Xmx12g","-jar",jar,"yak"]
    cases=[("bio-pat","r66",bio/"HG003.fa.gz",31,27,4,None),("bio-mat","r66",bio/"HG004.fa.gz",31,27,4,None)]
    for v in ("r66","r56"):
        for label in ("pat","mat"):
            cases.append((v+"-exact-"+label,v,fx/(label+".fa"),31,0,4,None))
        cases.append((v+"-bloom",v,fx/"pat.fa",21,20,3,None))
        cases.append((v+"-recount",v,fx/"pat.fa",21,20,3,fx/"recount.fa"))
    for k in (32,51,63):
        for label in ("pat","mat"):
            cases.append((f"r66-k{k}-"+label,"r66",fx/(label+".fa"),k,20,4,None))
    def compare_count(case):
        name,ver,reads,k,b,nh,recount=case
        d=out/name;d.mkdir()
        direct=d/"original.yak"
        command([executables[ver],"count","-t","4","-k",k,"-p","10","-b",b,"-H",nh,"-o",direct,reads]+([recount] if recount else []),d/"original.log")
        flags=["--reads",reads,"--k",k,"--prefix-bits",10,"--bloom-bits",b,"--bloom-hashes",nh]+(["--recount-reads",recount] if recount else [])
        for op in ("count","count-original"):
            more=["--executable",executables[ver],"--threads",4] if op.endswith("-original") else []
            command(java+[op]+flags+more+["--out",d/op],d/(op+".log"))
        data=encoded_counts([direct,d/"count/counts.yak",d/"count-original/counts.yak"])
        return dict(id=name,original_version=ver,k=k,bloom_bits=b,bloom_hashes=nh,explicit_recount=recount is not None,**data)
    # Limit simultaneous full-read hash tables; the technical fixtures are much smaller.
    with ThreadPoolExecutor(max_workers=2) as ex:count_rows=list(ex.map(compare_count,cases))
    dbs={'direct':'original.yak','adapter':'count-original/counts.yak','native':'count/counts.yak'}
    evals=[("human-default","bio-pat","bio-mat",bio/"HG002-MHC.fa",2,5,2,False,True),
           ("human-errors","bio-pat","bio-mat",bio/"HG002-MHC.fa",2,5,2,True,True),
           ("human-filtered","bio-pat","bio-mat",bio/"HG002-MHC.fa",3,8,4,True,False)]
    for n,filename,c,d,st,e,f in [('mixed','mixed',2,5,2,True,True),('zero','empty',2,5,2,False,True),('single','one',2,5,2,True,True),('streak','mixed',2,5,5,True,False),('uncalled','mixed',12,20,2,False,True)]:
        evals.append((n,'r66-exact-pat','r66-exact-mat',fx/(filename+'.fa'),c,d,st,e,f))
    for k in (32,51,63):
        evals.append((f'long-k{k}',f'r66-k{k}-pat',f'r66-k{k}-mat',fx/'mixed.fa',2,5,2,True,True))
    eval_rows=[]
    for name,pat,mat,assembly,c,d,min_streak,e,frags in evals:
        for origin in ('direct','native','adapter'):
            base=out/('eval-'+name+'-'+origin);base.mkdir()
            db=[out/pat/dbs[origin],out/mat/dbs[origin]]
            baseline=base/"original.tsv"
            command([executables['r66'],"trioeval","-t","1","-c",c,"-d",d,"-n",min_streak]+(["-e"] if e else [])+([] if frags else ["-F"])+db+[assembly],base/"original.log",baseline)
            reference=baseline if origin=='direct' else out/('eval-'+name+'-direct')/"original.tsv"
            ref,bytype,totals,sections=report(reference)
            for path in [baseline]:
                if path.read_bytes()!=ref:raise ValueError("Original executable reads equivalent databases differently")
            flags=["--paternal",db[0],"--maternal",db[1],"--assembly",assembly,"--min-count",c,"--mid-count",d,"--min-streak",min_streak,"--errors",str(e).lower(),"--fragments",str(frags).lower()]
            orders={}
            for op in ('trioeval','trioeval-original'):
                extra=["--executable",executables['r66'],"--threads",1] if op.endswith("-original") else []
                command(java+[op]+flags+extra+["--out",base/op],base/(op+'.log'))
                text,observed_counts,observed_totals,rows=report(base/op/'trioeval.tsv')
                if bytype!=observed_counts or totals!=observed_totals or sections!=rows:
                    raise ValueError(f"Mismatch in {name} {origin} {op}: field or record order changed within original row type")
                orders[op]=text==ref
            orientation=None
            if name.startswith("human-"):
                expected={"MHC_H1":"maternal","MHC_H2":"paternal"}
                observed={}
                for s in sections["S"]:
                    _,contig,pat_votes,mat_votes,*_=s.split("\t")
                    if contig in observed:raise ValueError("Repeated biological contig")
                    pat_votes,mat_votes=int(pat_votes),int(mat_votes)
                    observed[contig]="paternal" if pat_votes>mat_votes else "maternal" if mat_votes>pat_votes else "tie"
                if observed!=expected:raise ValueError("Observed marker majority disagrees with the independently published parental phase")
                orientation=dict(released_contigs=len(expected),concordant=len(expected),
                    original_mhc_reference="https://doi.org/10.1038/s41467-020-18564-9")
            eval_rows.append(dict(id=name,database_origin=origin,direct_complete_report_equal=True,
                      independent_parental_majority=orientation,
                      adapter_complete_report_equal=True,native_complete_report_equal=True,
                      native_byte_identical=orders['trioeval'],adapter_byte_identical=orders['trioeval-original'],
                      records_by_type=dict(bytype),original_totals=totals,min_count=c,mid_count=d,min_streak=min_streak,errors=e,fragments=frags))
    source=json.loads((w/"GIAB-SOURCES.json").read_text())
    receipt=dict(status="PASS",producer_sha256=sha(jar),producer_bytes=jar.stat().st_size,count_cases=count_rows,trioeval_cases=eval_rows,
         human_control=dict(parent_inputs=source['parents'],child_contigs=source['child_contigs'],independent_public_source=True),
         comparison="Every exact serialized bucket key and count, including saturation and long-k hash keys; all C,S,E,F,W,H,N row fields in their original per-type order. Byte-identical report flags separately record any cross-type ordering differences.")
    (out/'comparison.json').write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":main()
