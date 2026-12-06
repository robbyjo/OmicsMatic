"""Compare packaged native tables with complete original ColabFold files and independent source logs."""
import argparse
import collections
import csv
import hashlib
import json
import math
import re
import subprocess
import zipfile
from pathlib import Path


def hash_file(path):
    with path.open("rb") as raw:
        return hashlib.file_digest(raw,"sha256").hexdigest()


def table(path):
    with path.open(newline="") as raw:
        return list(csv.DictReader(raw,delimiter="\t"))


def direct(dirpath, out):
    cfg=json.loads((dirpath/"config.json").read_text())
    records=table(out/"models.tsv")
    residues=table(out/"residues.tsv")
    blocks=table(out/"pae-blocks.tsv")
    log=(dirpath/"log.txt").read_text()
    rows=collections.Counter()
    errors=collections.Counter()
    rank_outcomes=collections.Counter()
    for rec in records:
        job=rec["job"]
        key=f"rank_{int(rec['recorded_rank']):03}_{rec['model_type']}_model_{rec['model']}_seed_{int(rec['seed']):03}"
        score=json.loads((dirpath/f"{job}_scores_{key}.json").read_text())
        match=re.findall(r"\b"+re.escape(key)+r" pLDDT=(\S+) pTM=(\S+)(?: ipTM=(\S+))?",log)
        assert len(match)>=1,(key,"original ranking log absent")
        rank_outcomes[rec["comparison"]]+=1
        assert rec["comparison"] in ("agrees","rounding_or_missing_ambiguous")
        plddt=score["plddt"]
        plddt_mean=math.fsum(plddt)/len(plddt)
        delta=abs(float(rec["mean_plddt"])-plddt_mean)
        assert delta<1e-10
        errors["mean_plddt"]=max(errors["mean_plddt"],delta)
        errors["archived_log_mean_plddt"]=max(errors["archived_log_mean_plddt"],abs(float(match[-1][0])-plddt_mean))
        assert errors["archived_log_mean_plddt"]<=.055  # log prints 3 significant digits and score JSON is rounded
        assert float(rec["ptm"])==score["ptm"] and (float(rec["iptm"]) if rec["iptm"] else None)==score.get("iptm")
        assert abs(float(match[-1][1])-score["ptm"])<=0.0056
        if "iptm" in score: assert abs(float(match[-1][2])-score["iptm"])<=0.0056
        assert rec["rank_by"]==cfg["rank_by"]
        expected={"ptm":100*score["ptm"],"plddt":plddt_mean}
        if "iptm" in score:
            expected.update(iptm=100*score["iptm"],multimer=80*score["iptm"]+20*score["ptm"])
        assert abs(float(rec["reconstructed_score"])-expected[cfg["rank_by"]])<1e-10
        axis=collections.OrderedDict()
        pdb_conf=[]
        for line in (dirpath/f"{job}_unrelaxed_{key}.pdb").read_text().splitlines():
            if line.startswith("ATOM  ") and line[12:16].strip()=="CA":
                axis.setdefault(line[21],[]).append(int(line[22:26]))
                pdb_conf.append(float(line[60:66]))
        n=len(plddt)
        assert len(pdb_conf)==n
        errs=[abs(x-y) for x,y in zip(pdb_conf,plddt)]
        errors["pdb_bfactor_to_score_json"]=max(errors["pdb_bfactor_to_score_json"],max(errs))
        assert max(errs)<=0.010001
        wanted=[]
        regions={}
        for chain,values in axis.items():
            begin=len(wanted)
            wanted.extend([(begin+i+1,chain,i+1) for i in range(len(values))])
            regions[chain]=range(begin,len(wanted))
        def belongs(row):
            return all(rec[x]==row[x] for x in ["job","recorded_rank","model_type","model","seed"])
        actual=[r for r in residues if belongs(r)]
        assert [(int(r["position"]),r["chain"],int(r["chain_position"])) for r in actual]==wanted
        assert [float(r["plddt"]) for r in actual]==plddt
        rows["plddt_residues"]+=n
        pae=score["pae"]
        assert len(pae)==n and all(len(r)==n for r in pae)
        actual_blocks=[r for r in blocks if belongs(r)]
        assert len(actual_blocks)==1+len(regions)**2
        assert [(r["alignment_chain"],r["evaluated_chain"]) for r in actual_blocks]==[("","")]+[(a,b) for a in regions for b in regions]
        for r in actual_blocks:
            a=regions.get(r["alignment_chain"],range(n)); b=regions.get(r["evaluated_chain"],range(n))
            vals=[pae[i][j] for i in a for j in b]
            assert int(r["pairs"])==len(vals) and float(r["max_pae"])==max(vals)
            delta=abs(float(r["mean_pae"])-math.fsum(vals)/len(vals))
            assert delta<1e-9
            errors["directed_block_mean_pae"]=max(errors["directed_block_mean_pae"],delta)
        assert float(rec['reported_max_pae'])==score["max_pae"]
        rows['pae_values']+=n*n
        rows['directed_chain_blocks']+=len(regions)**2
        rows['ranked_logs_matched']+=1
        if int(rec['recorded_rank'])==1:
            gold=json.loads((dirpath/f"{job}_predicted_aligned_error_v1.json").read_text())
            if isinstance(gold,list): gold,=gold
            assert gold["predicted_aligned_error"]==pae
            rows['separate_rank1_pae_values']+=n*n
    return dict(original_version=cfg['version'],model_type=cfg['model_type'],rank_by=cfg['rank_by'],
                models=len(records),rows=dict(rows),max_absolute_difference=dict(errors),rank_outcomes=dict(rank_outcomes))


def run(args):
    args.out.mkdir(parents=True,exist_ok=False)
    cases={}
    j=args.jar.resolve()
    for d in map(Path,args.case):
        dest=args.out/d.name
        proc=subprocess.run(["java","-jar",str(j),"colabfold","scores","--results",str(d),"--out",str(dest)],
                            capture_output=True,text=True)
        if proc.returncode: raise RuntimeError(proc.stderr)
        cases[d.name]=direct(d,dest)
    # Preserve original file names and all actual source member bytes in the batch ZIP test.
    d=Path(args.case[-1])
    archive=args.out/(d.name+".result.zip")
    with zipfile.ZipFile(archive,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for file in sorted(d.iterdir()):
            if file.is_file() and (file.name=="config.json" or file.suffix in {".pdb",".json",".a3m"}):
                z.write(file,file.name)
    dest=args.out/"zip-restored"
    subprocess.run(["java","-jar",str(j),"colabfold","scores","--results",str(archive),"--out",str(dest)],check=True)
    for table_name in ["models.tsv","residues.tsv","pae-blocks.tsv"]:
        assert (dest/table_name).read_bytes()==(args.out/d.name/table_name).read_bytes()
    record=dict(status="PASS",jar_sha256=hash_file(j),cases=cases,zip_entrypoint=dict(original_case=d.name,
        all_three_tables_byte_equal=True),scope="Independent deposited human proteins and newly generated original human domain controls. Confidence comparisons use released precision.")
    args.receipt.write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["out","jar","receipt"]:p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--case",action="append",required=True)
    run(p.parse_args())
