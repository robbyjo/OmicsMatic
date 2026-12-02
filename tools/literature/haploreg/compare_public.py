"""Compare packaged live or offline HaploReg retrieval with independent Broad HTML views."""
import argparse
from collections import Counter
import csv
from decimal import Decimal,ROUND_HALF_UP
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

from capture_public import PROFILES,PAPER_IDS
from epigenome_key import detail_rows,epigenomes

HEADER="rsid\tpopulation\tthreshold\tprovider\tsha256\n"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf8",newline="") as stream:return list(csv.DictReader(stream,delimiter="\t"))


def html_frequency_matches(text,display):
    # The HTML view prints population frequencies to two decimal places, including zero.
    return Decimal(text).quantize(Decimal("0.01"),rounding=ROUND_HALF_UP)==Decimal(display)


def snapshot(source,dest,profile):
    pop,cutoff,ids=PROFILES[profile]
    dest.mkdir()
    lines=[]
    for ident in ids:
        target=dest/(ident+".tsv")
        shutil.copyfile(source/(profile+"-"+ident+".tsv"),target)
        lines.append(f"{ident}\t{pop}\t{cutoff}\tBroad-HaploReg-v4.2\t{sha(target)}\n")
    (dest/"manifest.tsv").write_text(HEADER+"".join(lines),encoding="utf8",newline="\n")


def verify_html(refs,dest,profile):
    pop,cutoff,ids=PROFILES[profile]
    results=read(dest/"results.tsv")
    queries={r["query_rsid"]:r for r in read(dest/"queries.tsv")}
    assert list(queries)==ids
    genes={(r["query_rsid"],r["variant"],r["annotation"]):r for r in read(dest/"genes.tsv")}
    chrom=read(dest/"chromatin.tsv")
    comparisons=gene_checks=state_checks=0
    blood={}
    for ident in ids:
        rows=[r for r in results if r["query_rsid"]==ident]
        assert int(queries[ident]["returned_records"])==len(rows)
        if ident=="rs999999999999":
            assert not rows and queries[ident]["status"]=="query-record-not-returned"
            continue
        if profile=="annotations":
            assert len(rows)==1
            r=rows[0];raw=detail_rows(refs/("detail-"+ident+".html"))
            sequence=next(row for row in raw if len(row)==13 and row[0].startswith("chr"))
            assert [r[k] for k in ("chr_hg38","pos_hg38","ref","alt")]==[sequence[2][3:],*sequence[3:6]]
            assert all(html_frequency_matches(r[k],v) for k,v in zip(("AFR","AMR","ASN","EUR"),sequence[6:10]))
            assert r["r2"]==r["dprime"]=="" and r["relationship"]=="queried"
            comparisons+=1
            for family in ("GENCODE","RefSeq"):
                g=genes[(ident,ident,family)]
                other=next(v for v in raw if len(v)==6 and v[0]==family)
                direction,distance=("0","0") if other[2]=="Within gene" else (other[1].rstrip("'"),other[2].replace(",",""))
                assert [g[k] for k in ("gene_id","gene_name","direction_code","distance_bp")]==[other[3],other[4],direction,distance]
                gene_checks+=1
            ep=epigenomes(refs/("detail-"+ident+".html"))
            expected=Counter((v[0],model,name,v[1],v[2],v[3]) for v in ep for model,vals in (("core15",v[4:5]),("imputed25",v[5:6]),("marks",v[6:10])) for name in vals if name)
            observed=Counter((x["epigenome_id"],x["annotation"],x["value"],x["group"],x["mnemonic"],x["description"]) for x in chrom if x["query_rsid"]==ident)
            assert observed==expected,(ident,list((observed-expected).items())[:3],list((expected-observed).items())[:3])
            state_checks+=sum(expected.values())
            if ident in PAPER_IDS[:2]:
                blood[ident]=dict(Counter(key[2] for key in observed if key[1]=="core15" and key[3]=="Blood & T-cell"))
        else:
            html_rows=[row for row in detail_rows(refs/(profile+"-"+ident+".html")) if len(row) in (23,24) and row[4].startswith("rs")]
            assert len(html_rows)==len(rows) and rows
            for html,r in zip(html_rows,rows):
                assert [r[k] for k in ("chr_hg38","pos_hg38","variant","ref","alt")]==[html[0],html[1],*html[4:7]]
                assert [Decimal(r[k]) for k in ("r2","dprime")]==[Decimal(x) for x in html[2:4]]
                assert all(html_frequency_matches(r[k],v) for k,v in zip(("AFR","AMR","ASN","EUR"),html[7:11]))
                comparisons+=1
    return dict(result_records=len(results),html_variant_comparisons=comparisons,gene_records_compared=gene_checks,chromatin_records_compared=state_checks,blood_t_cell_core_states=blood)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("java","jar","reference","out"):p.add_argument("--"+k,required=True,type=Path)
    p.add_argument("--live",action="store_true")
    a=p.parse_args();refs=a.reference.resolve();root=a.out.resolve();root.mkdir(exist_ok=False)
    manifest=json.loads((Path(__file__).resolve().parents[3]/"docs/literature/haploreg/REFERENCE-GCS.json").read_bytes())
    assert all(v["full_generation_readback"] and sha(refs/n)==v["sha256"] for n,v in manifest["files"].items())
    base=[str(a.java),"-jar",str(a.jar.resolve()),"haploreg"]
    def run(options,name,expected=0):
        dest=root/name
        r=subprocess.run([*base,*options,"--out",str(dest)],capture_output=True,text=True,timeout=400)
        warnings=dest/"WARNINGS.md"
        assert r.returncode==expected,(name,r.stderr,warnings.read_text(encoding="utf8") if warnings.exists() else "")
        if expected:
            assert warnings.stat().st_size>80 and not any((dest/f).exists() for f in ("queries.tsv","results.tsv","pairs.tsv","genes.tsv","chromatin.tsv","source"))
        return dest
    checks={}
    for profile,(pop,cutoff,ids) in PROFILES.items():
        snap=root/(profile+"-saved");snapshot(refs,snap,profile)
        controls=["--ids",",".join(ids),"--r2","query" if cutoff=="1.1" else cutoff,"--population",pop,"--epigenomes",str(refs/"epigenomes.tsv")]
        if profile=="eur":controls+=["--pairs","rs10494217:rs61806199,rs10494217:rs4659153"]
        if profile=="asn":controls+=["--pairs","rs6751481:rs74258942"]
        dest=run([*controls,"--snapshot",str(snap),"--snapshot-sha256",sha(snap/"manifest.tsv")],profile)
        checks[profile]=verify_html(refs,dest,profile)
        if (dest/"pairs.tsv").exists():checks[profile]["pairs"]=read(dest/"pairs.tsv")
        if a.live:
            live=run([*controls,"--allow-network","true"],profile+"-live")
            for tn in ("queries","results","genes","chromatin","pairs"):
                f=dest/(tn+".tsv")
                if f.exists():assert f.read_bytes()==(live/f.name).read_bytes(),(profile,tn,"live vs snapshot")
            checks[profile]["live_and_snapshot_tables_equal"]=True
    pair1,pair2=checks["eur"]["pairs"]
    assert pair1["status"]=="reported" and pair1["r2"]=="1" and pair2["r2"]=="" and pair2["status"]=="not-returned-over-250kb-on-hg38" and pair2["distance_hg38_bp"]=="304605"
    assert checks["asn"]["pairs"][0]["r2"]=="0.35"
    unmapped=[r for r in read(root/"asn/results.tsv") if not r["chr_hg38"]]
    assert len(unmapped)==1 and unmapped[0]["variant"]=="rs201107526" and unmapped[0]["r2"]=="0.34" and not unmapped[0]["pos_hg38"]
    assert "lack both hg38" in (root/"asn/WARNINGS.md").read_text(encoding="utf8")
    snap=root/"annotations-saved"
    args=["--ids","rs6751481"]
    controls=[("forbidden",args,3),("absent",[ *args,"--snapshot",str(root/"not-available")],3),
              ("wrong-threshold",[*args,"--snapshot",str(snap),"--r2","0.80","--population","EUR"],2),
              ("manifest-digest",[*args,"--snapshot",str(snap),"--snapshot-sha256","0"*64],2),
              ("malformed-id",["--ids","rs1,external","--snapshot",str(snap)],2),
              ("partial-missing",["--ids","rs6751481,rs1","--snapshot",str(snap)],3)]
    for label in ("tampered","changed-schema","incorrect-id"):
        folder=root/(label+"-source");shutil.copytree(snap,folder)
        payload=folder/"rs6751481.tsv";orig=sha(payload)
        if label=="incorrect-id":
            data=payload.read_bytes().replace(b"\trs6751481\r\n",b"\trs1\r\n").replace(b"\trs6751481\n",b"\trs1\n")
            assert data!=payload.read_bytes()
        else:data=b"changed header\n"
        payload.write_bytes(data)
        if label!="tampered":
            m=folder/"manifest.tsv";m.write_text(m.read_text().replace(orig,sha(payload)),encoding="utf8")
        controls.append((label,[*args,"--snapshot",str(folder)],2))
    for label,options,code in controls:run(options,label,code)
    result=dict(profiles=checks,negative_controls={label:code for label,opts,code in controls},missing_coordinate=unmapped[0],
                jar_sha256=sha(a.jar),reference_objects=len(manifest["files"]))
    (root/"comparison.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(json.dumps({k:v["result_records"] for k,v in checks.items()}))


if __name__=="__main__":
    main()
