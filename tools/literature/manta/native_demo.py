"""Validate native Manta review against every genuine result in the upstream 1.4.0 paired demonstration."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
from pathlib import Path


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def table(p):
    with p.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def source_data(p):
    with gzip.open(p,"rt") as stream:
        lines=[line.rstrip("\n") for line in stream]
    return [line for line in lines if line.startswith("#")], [line for line in lines if not line.startswith("#")]


def expected_support(p,ids):
    names=subprocess.check_output(["bcftools","query","-l",str(p)],text=True).splitlines()
    fmt="%ID[\t%PR:%SR:%FT]\n"
    text=subprocess.check_output(["bcftools","query","-u","-f",fmt,str(p)],text=True)
    result=[]
    for line in text.splitlines():
        key,*samples=line.split("\t")
        if key not in ids: continue
        assert len(samples)==len(names)
        for sample,calls in zip(names,samples):
            pr,sr,ft=calls.split(":")
            result.append([key,sample,*(pr if pr!="." else ".,.").split(","),
                            *(sr if sr!="." else ".,.").split(","),ft])
    return result


def main(jar,inputs,out):
    out.mkdir()
    # Independent point, homology-shifted and interior loci from the manufacturer's example.
    beds={"all":"8\t107653400\t107653550\tchr8\n11\t94975740\t94987880\tchr11\n",
          "shift":"8\t107653519\t107653520\tshifted_homology\n",
          "interior":"11\t94979999\t94980000\tinversion_interior\n",
          "outside":"11\t94988999\t94989000\toutside\n"}
    for key,b in beds.items():(out/(key+".bed")).write_text(b)
    headers,records=source_data(inputs/"somaticSV.vcf.gz")
    assert len(records)==5
    by_pos={int(r.split("\t")[1]):r.split("\t")[2] for r in records}
    assert set(by_pos)=={107653411,107653518,94975747,94975753,94987872}
    all_ids=set(by_pos.values())
    homology={by_pos[107653518],by_pos[94975747]}
    inv={by_pos[94975753]}
    profiles=[
        ("somatic_all","somaticSV","all","pass","breakpoints","point",all_ids),
        ("candidate_pass","candidateSV","all","pass","breakpoints","point",set()),
        ("candidate_all","candidateSV","all","all","breakpoints","point",all_ids),
        ("homology_point","somaticSV","shift","pass","breakpoints","point",set()),
        ("homology_ci","somaticSV","shift","pass","breakpoints","confidence",homology),
        ("interior_breakpoints","somaticSV","interior","pass","breakpoints","point",set()),
        ("interior_span","somaticSV","interior","pass","span","point",inv),
        ("outside","somaticSV","outside","all","span","confidence",set()),
        ("empty_diploid","diploidSV","all","all","breakpoints","point",set()),
        ("empty_small","candidateSmallIndels","all","all","breakpoints","point",set())]
    results={}
    for name,source,target,filt,match,coord,expected in profiles:
        vcf=inputs/(source+".vcf.gz");dest=out/name
        cmd=["java","-jar",str(jar),"manta","review-loci","--vcf",str(vcf),"--targets",str(out/(target+".bed")),
             "--filter",filt,"--match",match,"--coordinates",coord,"--out",str(dest)]
        with (out/(name+".log")).open("w") as log:
            subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
        header,body=source_data(vcf)
        present={r.split("\t")[2] for r in body}
        assert expected<=present
        wanted=[*header,*[r for r in body if r.split("\t")[2] in expected]]
        assert (dest/"candidates.vcf").read_text().splitlines()==wanted
        support=table(dest/"support.tsv")
        assert [list(r.values()) for r in support]==expected_support(vcf,expected)
        evidence=table(dest/"evidence.tsv")
        assert not any(r["decision"]=="UNRESOLVED" for r in evidence)
        if body:
            assert sorted(r["pair_status"] for r in evidence)==["reciprocal_confidence","reciprocal_exact","single_record"]
        values=table(dest/"summary.tsv")[0]
        assert int(values["selected_records"])==len(expected) and int(values["input_records"])==len(body)
        results[name]={"input_records":len(body),"evaluated_junctions":len(evidence),
                       "selected_records":len(expected),"support_rows":len(support),
                       "selected_junctions":int(values["selected"]),"vcf_bytes_sha256":sha(dest/"candidates.vcf"),
                       "read_support_sha256":sha(dest/"support.tsv")}
    record={"status":"PASS","version":"1.4.0","benchmark":"Paired TCGA Benchmark 4 HCC1954 / HCC1954_BL original Manta demo",
            "jar_sha256":sha(jar),"source_vcf_sha256":{f.name:sha(f) for f in inputs.glob("*.vcf.gz")},
            "comparison":"All selected source VCF fields, record order, and both sample read-support fields (bcftools query).",
            "profiles":results}
    (out/"NATIVE-DEMO.json").write_text(json.dumps(record,indent=2)+"\n")
    print("Validated",len(results),"profiles and",sum(r["support_rows"] for r in results.values()),"sample support rows.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","inputs","out"):parser.add_argument(name,type=Path)
    args=parser.parse_args(); main(args.jar,args.inputs,args.out)
