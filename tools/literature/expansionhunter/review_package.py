"""Numerically qualify packaged ExpansionHunter review on all original benchmark fields."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import itertools
import json
import math
from pathlib import Path
import sqlite3
import subprocess

from review_source import FIELDS,GROUPS,SOURCES,sha,reflect

def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter="\t")

def call(jar,op,path,out):
    result=subprocess.run(["java","-Xmx512m","-jar",str(jar),"expansionhunter","review-genotypes",op,str(path),"--out",str(out)],capture_output=True,text=True)
    if result.returncode:raise RuntimeError(result.stderr[-1500:]+result.stdout[-1500:])

def validate_group(root,jar,group,out):
    op="--json" if group=="HG002" else "--json-list"
    source=next((root/group).glob("*.json")) if group=="HG002" else root/(group+".list")
    call(jar,op,source,out)
    db=sqlite3.connect("file:"+str(root/"source.sqlite")+"?mode=ro",uri=True)
    scientific=json.loads((root/"REVIEW-SOURCE.json").read_bytes())["groups"][group]
    seen=set();counts=Counter()
    grouped=itertools.groupby(rows(out/"histograms.tsv"),key=lambda r:(r["sample"],r["locus_id"],r["variant_id"]))
    hkey,hrows=next(grouped,(None,None))
    for r in rows(out/"repeats.tsv"):
        id=r["variant_id"]; assert id not in seen
        seen.add(id)
        item=db.execute("select fields,hist from raw where grp=? and id=?",(group,id)).fetchone()
        assert item is not None
        exp=json.loads(item[0]);key=(r["sample"],r["locus_id"],id)
        for k,v in zip(FIELDS,exp,strict=True):
            if k=="coverage":
                assert float(v)==float(r[k]),(group,id,k)
            else:
                assert r[k]==str(v),(group,id,k,r[k],v)
        h=json.loads(item[1]); want={(k,int(b)):n for k,d in zip(SOURCES,h,strict=True) for b,n in d.items()}
        if want:
            assert hkey==key,(group,"histogram record order",key,hkey)
            observed=list(hrows); got={(z["evidence"],int(z["units"])):int(z["reads"]) for z in observed}
            assert len(observed)==len(want) and got==want,(group,"histogram mismatch",id)
            hkey,hrows=next(grouped,(None,None))
        counts["histogram_bins"]+=len(want);counts["read_observations"]+=sum(want.values())
        counts["genotypes"]+=1;counts["table_fields"]+=len(FIELDS);counts[r["status"]]+=1
    assert hkey is None and len(seen)==scientific["counts"]["variants"] and counts["histogram_bins"]==scientific["counts"]["hist_bins"]
    assert list(rows(out/"small-variants.tsv"))==[] and counts["NO_CALL"]==scientific["status"]["NO_CALL"]
    summary=list(rows(out/"summary.tsv"));assert len(summary)==1
    assert int(summary[0]["repeat_variants"])==counts["genotypes"] and int(summary[0]["samples"])==1 and int(summary[0]["no_call"])==counts["NO_CALL"]
    warn=(out/"WARNINGS.md").read_text()
    assert "uncalled" in warn.lower() and str(counts["NO_CALL"]) in warn
    db.close()
    return dict(status="PASS",counts=dict(counts),source_files=1 if group=="HG002" else len((root/(group+".list")).read_text().splitlines()),no_call_warning=True)

def paired(root,jar,stage):
    d=root/"paired";jo=stage/"paired_json";vo=stage/"paired_vcf"
    call(jar,"--json",d/"genotypes.json",jo);call(jar,"--vcf",d/"genotypes.vcf",vo)
    src=json.loads((d/"genotypes.json").read_bytes());sample=src["SampleParameters"]["SampleId"]
    roles={v["VariantId"]:(l,v) for l in src["LocusResults"].values() for v in l["Variants"].values()}
    vf=("%CHROM","%POS","%REF","%ALT","%FILTER","%INFO/VARID","%INFO/END","%INFO/REF","%INFO/RU")
    fmt=("GT","SO","REPCN","REPCI","ADSP","ADFL","ADIR","AD","LC")
    command=["bcftools","query","-f","\\t".join(vf)+"["+"".join("\\t%"+v for v in fmt)+"]\\n",str(d/"genotypes.vcf")]
    ref={}
    for line in subprocess.check_output(command,text=True).splitlines():
        f=line.split("\t");assert len(f)==len(vf)+len(fmt);ref[f[5]]=dict(zip(("chrom","pos","ref","alt","filter","id","end","ref_cn","ru",*fmt),f))
    assert len(ref)==len(roles)
    counts=Counter()
    for name in ["repeats.tsv","small-variants.tsv"]:
        a={r["variant_id"]:r for r in rows(jo/name)};b={r["variant_id"]:r for r in rows(vo/name)}
        assert a.keys()==b.keys()
        for id,r in a.items():
            l,v=roles[id];bc=ref[id];t=b[id]
            assert t["filter"]==bc["filter"] and r["filter"]=="." and t["sample"]==r["sample"]==sample
            if name=="repeats.tsv":
                ef,hist,_,_=reflect(sample,l,v)
                for s,value in zip(FIELDS,ef,strict=True):
                    if s=="coverage":assert float(value)==float(r[s])
                    else:assert r[s]==str(value)
                assert r["chrom"]==t["chrom"]==bc["chrom"] and r["start0"]==t["start0"]==bc["pos"] and r["end0"]==t["end0"]==bc["end"]
                assert r["motif"]==t["motif"]==bc["ru"] and r["reference_copies"]==t["reference_copies"]==bc["ref_cn"]
                for k in ("gt","so","repcn","repci","adsp","adfl","adir"):assert r[k]==t[k]==bc[k.upper()]
                counts["repeat_records"]+=1
            else:
                assert r["gt"]==t["gt"]==bc["GT"] and r["subtype"]==v["VariantSubtype"]
                assert r["ref_reads"]==t["ref_reads"]==str(v["CountOfRefReads"])==bc["AD"].split(",")[0]
                assert r["alt_reads"]==t["alt_reads"]==str(v["CountOfAltReads"])==bc["AD"].split(",")[1]
                assert t["vcf_ref"]==bc["ref"] and t["vcf_alt"]==bc["alt"] and t["vcf_pos"]==bc["pos"]
                for key,sk in (("original_ref_status","StatusOfRefAllele"),("original_alt_status","StatusOfAltAllele")):assert r[key]==v[sk]
                for key,sk in (("original_ref_log10_lr","LogLikelihoodRefAllelePresent"),("original_alt_log10_lr","LogLikelihoodAltAllelePresent")):assert float(r[key])==float(v[sk])
                assert r["reference_region"]==v["ReferenceRegion"] and int(r["ploidy"])==l["AlleleCount"] and float(r["read_length"])==l["ReadLength"]
                counts["small_variant_records"]+=1
            assert r["status"]==t["status"] and math.isclose(float(r["coverage"]),float(t["coverage"]),abs_tol=5.1e-7)
            assert math.isclose(float(t["coverage"]),float(bc["LC"]),rel_tol=1e-5)
    return dict(status="PASS",**counts,raw_json_sha256=sha(d/"genotypes.json"),raw_vcf_sha256=sha(d/"genotypes.vcf"),
      source="Independent original v5 run on HG002 NIST 2 x 250 paired reads. Exact repeat allele fields verified by BCFtools and both native input routes.")

def main(a):
    root=a.root.resolve();jar=a.jar.resolve();assert sha(jar)==a.sha256
    stage=root/a.stage;stage.mkdir(exist_ok=False)
    with ThreadPoolExecutor(max_workers=3) as t:
        tasks={g:t.submit(validate_group,root,jar,g,stage/g) for g in GROUPS}
        original=paired(root,jar,stage)
        groups={g:f.result() for g,f in tasks.items()}
    (root/a.receipt).write_text(json.dumps(dict(status="PASS",jar_sha256=a.sha256,heap_per_java_process="512 MiB",groups=groups,paired=original,
      science_scope="Direct reconstruction of all native repeat and support tables, per-variant and per-histogram numerical comparisons to the original data, independently extracted actual VCF arithmetic on the regional HG002 experiment, and rechecked no-call reporting."),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256")
    p.add_argument("--stage",default="package");p.add_argument("--receipt",default="REVIEW-PACKAGE.json")
    main(p.parse_args())
