"""Check every pair using source calls on at most 32 people and exact BED subsets."""
import argparse,collections,json
from pathlib import Path
import numpy as np
from native_cases import original

def records(path):
    return [tuple(x.split()) for x in path.read_text().splitlines() if x.strip()] if path.exists() else []

def subset(prefix,target,fam,raw,indices):
    b=target/"panel";target.mkdir()
    b.with_suffix(".fam").write_text("\n".join(fam[x] for x in indices)+"\n")
    b.with_suffix(".bim").hardlink_to(prefix.with_suffix(".bim"))
    packed=np.zeros((len(raw),(len(indices)+3)//4),dtype=np.uint8)
    for k,s in enumerate(indices):packed[:,k//4]|=((raw[:,s//4]>>(2*(s%4)))&3)<<(2*(k%4))
    b.with_suffix(".bed").write_bytes(bytes([108,27,1])+packed.tobytes());return b

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",type=Path,required=True);p.add_argument("--ibis",type=Path,required=True)
    a=p.parse_args();root=a.work;manifest=json.loads((root/"native-cases.json").read_text())
    tileroot=root/"tiles";tileroot.mkdir()
    for pop in ("CEU","FIN"):
        prefix=root/pop/"mapped";d=tileroot/pop;d.mkdir()
        fam=prefix.with_suffix(".fam").read_text().splitlines();ids=[r.split()[1] for r in fam]
        n=len(ids);width=(n+3)//4
        raw=np.fromfile(prefix.with_suffix(".bed"),dtype=np.uint8,offset=3).reshape(-1,width)
        profiles=[c for c in manifest if c["name"].startswith(pop.lower()+"-")]
        totals={c["name"]:collections.defaultdict(list) for c in profiles}
        groups=[list(range(i,min(n,i+16))) for i in range(0,n,16)]
        for i,left in enumerate(groups):
            for j,right in enumerate(groups[i:],i):
                selected=left if i==j else left+right
                assert len(selected)<=32
                target=d/f"{i}-{j}";b=subset(prefix,target,fam,raw,selected)
                for c in profiles:
                    original(target,a.ibis,dict(c,bfile=str(b)))
                    for ext in ("seg","hbd"):
                        file=target/"direct"/c["name"]/("ibis."+ext)
                        for r in records(file):
                            if ext=="hbd" and i!=j:continue
                            if ext=="seg" and i!=j and not (ids.index(r[0]) in left and ids.index(r[1]) in right):continue
                            totals[c["name"]][ext].append(r)
        for c in profiles:
            dest=root/"verified-original"/c["name"];dest.mkdir(parents=True)
            for ext in ("seg","hbd"):
                with (dest/("ibis."+ext)).open("w") as f:
                    for r in sorted(totals[c["name"]][ext]):f.write("\t".join(r)+"\n")
        upper=[i for i in range(n) if i%64>=32]
        whole={r[:2] for r in records(root/"direct"/(pop.lower()+"-all")/"ibis.seg") if r[5]=="IBD2" and float(r[8])>68}
        expected={(ids[x],ids[y]) for k,x in enumerate(upper) for y in upper[k+1:]}
        assert whole==expected and len(whole)==595
        geno=np.array([(raw[:,x//4]>>(2*(x%4)))&3 for x in upper])
        diffs=[]
        for k in range(len(upper)):
            for m in range(k+1,len(upper)):
                both=(geno[k]!=1)&(geno[m]!=1)
                diffs.append(int(np.count_nonzero((geno[k]!=geno[m])&both)))
        assert min(diffs)>1000
        known=records(root/"verified-original"/(pop.lower()+"-all")/"ibis.seg")
        clean={r[:2] for r in known if r[5]=="IBD2" and float(r[8])>68}
        assert not whole.intersection(clean)
        finding=dict(source_individuals=n,whole_chr_ibd2_pairs=len(whole),affected_people=len(upper),minimum_measured_discordances=min(diffs),maximum_measured_discordances=max(diffs),subjects_per_source_call_at_most=32,pair_partitions=len(groups)*(len(groups)+1)//2,all_pairs_tested=n*(n-1)//2,full_chr_ibd2_confirmed_by_small_pairs=len(whole & clean))
        # Reorder the same pair to the source's 32nd/33rd or 33rd/34th slots.
        q=[32,33];others=[x for x in range(n) if x not in q];orderings={}
        for label,order in (("both-early",q+others[:32]),("crossing-32",others[:31]+q+others[31:32]),("both-upper",others[:32]+q),("two-alone",q)):
            target=d/label;b=subset(prefix,target,fam,raw,order);one={}
            for mode in ("ibd1","all"):
                c=next(c for c in profiles if c["name"].endswith("-"+mode))
                original(target,a.ibis,dict(c,bfile=str(b)))
                selected=[list(r[2:]) for r in records(target/"direct"/c["name"]/"ibis.seg") if set(r[:2])=={ids[q[0]],ids[q[1]]}]
                one[mode]=selected
            orderings[label]=one
        finding["fixed_pair_fam_reorder"]=orderings
        assert orderings["both-early"]==orderings["two-alone"] and orderings["both-upper"]!=orderings["two-alone"]
        (d/"source-discrepancy.json").write_text(json.dumps(finding,indent=2)+"\n")
        print(pop,finding,flush=True)

if __name__=="__main__":main()
