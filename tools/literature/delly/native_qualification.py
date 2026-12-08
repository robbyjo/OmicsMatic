"""Independently verify four published gates and DELLY 0.7.6 release filtering on human data."""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
from collections import Counter
from pathlib import Path


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def run(argv, log):
    with log.open("w") as stream:
        subprocess.run(list(map(str,argv)), stdout=stream, stderr=subprocess.STDOUT,check=True)


def records(bcf):
    fmt = "%CHROM\t%POS\t%END\t%ID\t%INFO/MAPQ\t%INFO/PRECISE[\t%GT:%DV:%RV]\n"
    data = subprocess.check_output(["bcftools","query","-f",fmt,str(bcf)],text=True)
    names = subprocess.check_output(["bcftools","query","-l",str(bcf)],text=True).splitlines()
    result = {}
    for line in data.splitlines():
        chrom,pos,end,variant,mq,precise,*values = line.split("\t")
        if variant in result or len(values)!=len(names):
            raise ValueError("Nonunique event or sample mismatch: "+variant)
        result[variant] = (chrom,int(pos),int(end),int(mq),precise=="1",
                           dict(zip(names,[x.split(":") for x in values])))
    return result


def check_paper(jar, joint, run_dir, panel_file, discoveries):
    joint_bcf = joint/"panel.bcf"
    site = records(discoveries)
    calls = records(joint_bcf)
    assert list(site)==list(calls)
    panel = panel_file.read_text().splitlines()
    assert len(set(panel))==len(panel)==20
    for key, row in calls.items():
        assert row[:5]==site[key][:5] and len(row[5])==len(panel)+2
    result = {}
    distribution = Counter()
    for mode in ["delly","dv","rv","sum"]:
        expected = {}
        for variant,(chrom,pos,end,mq,precise,samples) in calls.items():
            alleles = [int(a) for sample in panel for a in re.split("[|/]",samples[sample][0]) if a!="."]
            ac,an = sum(alleles),len(alleles)
            af = ac/an if an else None
            field = {"dv":"DV","rv":"RV","sum":"DV+RV","delly":"RV" if precise else "DV"}[mode]
            def support(sample):
                _,dv,rv=samples[sample]
                if field=="DV+RV":
                    return int(dv)+int(rv)
                return int(dv if field=="DV" else rv)
            tumor,normal=support("HCC1954T"),support("HCC1954N")
            reasons = []
            if tumor<2:reasons.append("tumor_support")
            if normal>1:reasons.append("normal_support")
            if mq<15:reasons.append("mapping_quality")
            if af is None:reasons.append("missing_panel_AF")
            elif af>.05:reasons.append("panel_frequency")
            expected[variant]=(chrom,pos,field,tumor,normal,mq,ac,an,af,
                               "UNTESTABLE" if af is None else "REJECT" if reasons else "PASS",",".join(reasons) or ".")
            if mode=="delly":
                distribution[f"AC={ac},AN={an}"]+=1
        formats={}
        for extension in ["bcf","vcf"]:
            out=run_dir/f"paper-{mode}-{extension}"
            args=["java","-jar",jar,"delly","p042-filter","--vcf",joint/f"panel.{extension}",
                  "--tumor","HCC1954T","--normal","HCC1954N","--support-mode",mode,
                  "--panel-samples",panel_file,"--out",out]
            run(args,out.with_suffix(".log"))
            evidence=table(out/"evidence.tsv")
            assert len(evidence)==len(expected)
            assert len(set(r["id"] for r in evidence))==len(expected)
            for r in evidence:
                x=expected[r["id"]]
                assert (r["chrom"],int(r["pos"]),r["support_field"],int(r["tumor_reads"]),
                        int(r["normal_reads"]),int(r["mapq"]),int(r["panel_ac"]),int(r["panel_an"]),
                        None if r["panel_af"]=="." else float(r["panel_af"]),r["decision"],r["reason"])==x
            passed=[r["id"] for r in evidence if r["decision"]=="PASS"]
            ids=subprocess.check_output(["bcftools","query","-f","%ID\n",str(out/"calls.vcf")],text=True).splitlines()
            assert passed==ids
            formats[extension]=digest(out/"evidence.tsv")
        assert formats["vcf"]==formats["bcf"]
        result[mode]={"decisions":dict(Counter(r[-2] for r in expected.values())),
                      "reasons":dict(Counter(v for r in expected.values() for v in r[-1].split(",") if v!=".")),
                      "evidence_sha256":formats["vcf"]}
    return {"sites":len(calls),"control_allele_distribution":dict(distribution),"support_modes":result}

def check_release(jar, caller, discoveries, work):
    roles=work/"matched-pair.tsv"
    roles.write_text("HCC1954T\ttumor\nHCC1954N\tcontrol\n")
    result={}
    for label,extra,native in [
        ("defaults",[],[]),
        ("regional",["-m","0","-a","0.1","-c","0.05","-v","5"],
         ["--min-size","0","--min-af","0.1","--max-control-af","0.05","--min-coverage","5"])]:
        original=work/f"release-{label}.bcf"
        run([caller,"filter","-t","DEL","-f","somatic","-s",roles,*extra,"-o",original,discoveries],
            work/f"release-{label}.log")
        out=work/f"native-{label}"
        run(["java","-jar",jar,"delly","somatic-filter","--vcf",discoveries,"--samples",roles,
             *native,"--out",out],work/f"native-{label}.log")
        def selection(path):
            rows=subprocess.check_output(["bcftools","query","-f",
                "%CHROM\t%POS\t%END\t%ID\t%INFO/SOMATIC\t%INFO/RDRATIO[\t%GT:%DV:%RV]\n",str(path)],text=True)
            return [line.split("\t") for line in rows.splitlines()]
        a,b=selection(original),selection(out/"calls.vcf")
        assert len(a)==len(b)
        for x,y in zip(a,b):
            assert x[:5]+x[6:]==y[:5]+y[6:] and math.isclose(float(x[5]),float(y[5]),rel_tol=0.000001)
        result[label]={"source_accepted":len(a),"native_accepted":len(b),
                       "source_filter_options":extra,"native_filter_options":native}
    assert result["regional"]["source_accepted"]>0
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["jar","caller","discovery","root","result"]:
        p.add_argument(key,type=Path)
    args=p.parse_args()
    args.result.mkdir()
    out={"jar_sha256":digest(args.jar),"original_release":"0.7.6","caller_sha256":digest(args.caller),
         "de_novo_bcf_sha256":digest(args.discovery),"joint_bcf_sha256":digest(args.root/"joint"/"panel.bcf"),
         "individual_donor_results":"retained on authorized host",
         "reference_panel_extraction_sha256":digest(args.root/"normal-panel-provenance.json")}
    out["p042_independent_regional_test"]=check_paper(args.jar,args.root/"joint",args.result,
                                                       args.root/"normal-panel-samples.txt",args.discovery)
    out["direct_source_somatic"]=check_release(args.jar,args.caller,args.discovery,args.result)
    (args.result/"NATIVE-RESULTS.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
