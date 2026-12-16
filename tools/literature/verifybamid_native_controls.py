"""Qualify 1.x whole-sample estimates on public human exome reads with independent array genotypes."""
import argparse
import concurrent.futures
import itertools
import math
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import zipfile


DONOR_URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/data/"
             "CEU/NA12890/exome_alignment/NA12890.alt_bwamem_GRCh38DH.20150826.CEU.exome.cram")
FRACTIONS = (0, 10, 25, 50, 100)


def run(*args, cwd=None, stdout=None):
    return subprocess.run([str(a) for a in args], check=True, cwd=cwd, stdout=stdout)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(d, vcf, bam, fasta):
    d.mkdir(parents=True, exist_ok=True)
    raw = d / "public"
    raw.mkdir(exist_ok=True)
    target = raw / "array-chr20.vcf"
    bed = raw / "positions.bed"
    count = 0
    with vcf.open() as source, target.open("w") as out, bed.open("w") as intervals:
        for line in source:
            if line.startswith("#"):
                out.write(line)
                continue
            c, pos, *_ = line.split("\t", 2)
            if c.removeprefix("chr") != "20":
                continue
            out.write(line)
            intervals.write(f"chr20\t{int(pos)-1}\t{pos}\n")
            count += 1
    if count == 0:
        raise ValueError("No chromosome 20 SNPs in provided matched array panel")
    for name, source in [("primary", bam), ("donor", DONOR_URL)]:
        path = raw / f"{name}.bam"
        if not path.exists():
            temporary = raw / f"{name}.part.bam"
            run("samtools", "view", "-@", "2", "-T", fasta, "-b", "-M", "-L", bed,
                "-o", temporary, source, cwd=raw)
            run("samtools", "quickcheck", temporary)
            temporary.rename(path)
        run("samtools", "index", path)
    (d / "input-provenance.json").write_text(json.dumps({
        "array_source_file": vcf.name, "complete_array_sha256": sha(vcf), "chr20_panel_markers": count,
        "original_read_source": bam.name, "additional_IGSR_alignment": DONOR_URL,
        "selection": "All reads overlapping all matched directly typed chromosome-20 panel loci",
        "samtools": subprocess.check_output(["samtools","--version"],errors="replace").splitlines()[0],
        "sources_sha256": {p.name: sha(p) for p in sorted(raw.iterdir()) if p.is_file() and p.suffix in (".bam",".bai",".bed",".vcf")},
    }, indent=2) + "\n")


def mix(d):
    raw = d / "public"
    mixes = d / "mixtures"
    mixes.mkdir(exist_ok=True)
    for pct in FRACTIONS:
        output = mixes / f"p{pct}.bam"
        if output.is_file():
            continue
        fragments = []
        for idx, (name, fraction) in enumerate([("primary", 100 - pct), ("donor", pct)]):
            if fraction == 0:
                continue
            extract = mixes / f"{name}-{pct}-subsampled.bam"
            annotated = mixes / f"{name}-{pct}-rg.bam"
            cmd = ["samtools", "view", "-b", "-o", extract]
            if fraction != 100:
                cmd += ["--subsample-seed", str(38173 + idx), "--subsample", str(fraction/100)]
            run(*cmd, raw / f"{name}.bam")
            run("samtools", "addreplacerg", "-r", "ID:"+name, "-r", "SM:NA12878", "-m", "overwrite_all",
                "-o", annotated, extract)
            fragments.append(annotated)
        merged = mixes / f"p{pct}.with-original-headers.bam"
        run("samtools", "merge", "-o", merged, *fragments)
        header = subprocess.check_output(["samtools","view","-H",str(merged)],text=True)
        active = [row for row in header.splitlines() if not row.startswith("@RG") or
                  any(tag in ("ID:primary","ID:donor") for tag in row.split("\t"))]
        with output.open("wb") as out:
            subprocess.run(["samtools","reheader","-",str(merged)],input=("\n".join(active)+"\n").encode(),stdout=out,check=True)
        run("samtools", "index", output)
    print("Complete mixture BAMs:", len(FRACTIONS))


def empty_control(d,batch,jar,runtimes):
    # Preserve the stock optimizer outcome as observed, and verify that native refuses an empty fit.
    empty = batch / "empty.bam"
    run("samtools","view","-H","-b","-o",empty,d/"mixtures"/"p0.bam")
    run("samtools","index",empty)
    check = {}
    for version in ["1.1.1","1.1.3"]:
        case=batch/("empty-"+version)
        case.mkdir(exist_ok=True)
        panel=d/"public"/"array-chr20.vcf"
        with (case/"commands.log").open("w") as log:
            stock=subprocess.run([str(runtimes/version/"bin"/"verifyBamID"),"--noPhoneHome","--ignoreRG","--site","--bam",str(empty),"--vcf",str(panel),"--out",str(case/"stock")],stdout=log,stderr=log)
            project=subprocess.run(["java","-jar",str(jar),"verifybamid","estimate","--mode","site","--runtime-version",version,"--bam",str(empty),"--vcf",str(panel),"--out",str(case/"native"),"--no-config","--no-log"],stdout=log,stderr=log)
        if project.returncode != 2 or (case/"native"/"selfSM.tsv").exists():
            raise ValueError("Native empty control published a fit")
        entry={"direct_returncode":stock.returncode,"native_returncode":project.returncode,"native_estimate_published":False}
        if (case/"stock.selfSM").is_file():
            a=read_summary(case/"stock.selfSM")
            entry["direct_zero_read_result"]={k:a[k] for k in ["#SNPS","#READS","FREEMIX","FREELK1","FREELK0"]}
        check[version]=entry
    return check


def read_summary(path):
    with path.open() as stream:
        return next(csv.DictReader(stream, delimiter="\t"))


def numeric(text):
    try:
        value = float(text)
        return value if math.isfinite(value) else None
    except ValueError:
        return None


def compare(d, jar, runtimes):
    native = ["java", "-Xmx1g", "-jar", str(jar), "verifybamid", "estimate"]
    panel = d / "public" / "array-chr20.vcf"
    batch = d / ("output-" + sha(jar)[:16])
    batch.mkdir(exist_ok=True)
    def one(item):
        version, pct, mode, profile = item
        case = batch / (f"{version}-{pct}-{mode}" + ("" if profile == "precise" else "-"+profile))
        case.mkdir(exist_ok=True)
        output = case / "upstream"
        bam = d / "mixtures" / f"p{pct}.bam"
        exe = runtimes / version / "bin" / "verifyBamID"
        stock_flags = [] if profile == "default-quality" else ["--precise"]
        project_flags = ["--precise", "false" if profile == "default-quality" else "true"]
        if profile == "deep-overlaps":
            stock_flags += ["--maxDepth","1000","--ignoreOverlapPair"]
            project_flags += ["--max-depth","1000","--count-overlaps","true"]
        with (case/"commands.log").open("w") as log:
            subprocess.run([str(exe),"--noPhoneHome","--ignoreRG",*stock_flags,"--"+mode,"--vcf",str(panel),
                            "--bam",str(bam),"--out",str(output)],stdout=log,stderr=log,check=True)
            subprocess.run(native+["--runtime-version",version,*project_flags,"--mode",mode,
                            "--bam",str(bam),"--vcf",str(panel),"--out",str(case/"java"),"--no-config","--no-log"],
                            stdout=log,stderr=log,check=True,cwd=case)
        report = {}
        for suffix in (["selfSM","bestSM"] if mode == "best" else ["selfSM"]):
            expected = read_summary(output.with_suffix("."+suffix))
            actual = read_summary(case/"java"/(suffix+".tsv"))
            if expected.keys() != actual.keys():
                raise ValueError(f"{case.name}: header mismatch")
            departures = {}
            for k in expected:
                if k in {"#SEQ_ID","RG","CHIP_ID","#SNPS","#READS"}:
                    if expected[k] != actual[k]: raise ValueError(f"{case.name} mismatched ID/count field {k}")
                else:
                    a,b = numeric(expected[k]),numeric(actual[k])
                    if (a is None) != (b is None): raise ValueError(f"{case.name} numeric mask differs for {k}")
                    if a is not None:
                        delta=abs(a-b)
                        tolerance = 0.00002 if k.endswith("MIX") else 0.011 if "LK" in k else 0.00011
                        if delta > tolerance: raise ValueError(f"{case.name} differs for {k}: {a} vs {b}")
                        departures[k]=delta
            report[suffix]={"columns":len(actual), "exact_literal_fields":sum(expected[k]==actual[k] for k in expected),
                            "absolute_difference":departures,"snps":int(actual["#SNPS"]),"observations":int(actual["#READS"]),
                            "freemix":numeric(actual["FREEMIX"]),"chipmix":numeric(actual["CHIPMIX"]),
                            "best_or_self_declared_primary":actual["CHIP_ID"]=="NA12878"}
        depth=output.with_suffix(".depthSM").read_text().splitlines()
        if depth != (case/"java"/"depthSM.tsv").read_text().splitlines():
            raise ValueError(f"{case.name} cumulative depth table differs")
        report["matched_depth_rows"]=len(depth)-1
        return case.name,report

    choices=list(itertools.product(("1.1.1","1.1.3"),FRACTIONS,("site","self","best"),("precise",)))
    choices += list(itertools.product(("1.1.1","1.1.3"),(25,),("site","self"),("default-quality","deep-overlaps")))
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        result=dict(pool.map(one,choices))
    if max(result[f"1.1.3-{p}-self"]["selfSM"]["chipmix"] for p in [10,25,50]) < .05:
        raise ValueError("Nonzero mixtures did not challenge the genotype estimator")
    if result["1.1.3-0-best"]["bestSM"]["best_or_self_declared_primary"] is not True:
        raise ValueError("Independent chip did not identify original public primary exome")
    diagnostics = empty_control(d,batch,jar,runtimes)
    receipt={"no_observations":diagnostics,"jar_sha256":sha(jar),"verifier_sha256":sha(Path(__file__)),"upstream_sha256":{
        version:sha(runtimes/version/"bin"/"verifyBamID") for version in ["1.1.1","1.1.3"]},
        "source":json.loads((d/"input-provenance.json").read_text()),"intended_donor_read_sampling_percent":list(FRACTIONS),
        "source_alignment_records":{name:int(subprocess.check_output(["samtools","view","-c",str(d/"public"/f"{name}.bam")]))
                                    for name in ("primary","donor")},
        "mixture_record_counts":{str(pct):{name:int(subprocess.check_output(["samtools","view","-c","-r",name,str(d/"mixtures"/f"p{pct}.bam")]))
                                           for name in ("primary","donor")} for pct in FRACTIONS},
        "pairwise_direct_native_comparisons":len(result),"output_summary_rows":sum(len(value)-1 for value in result.values()),
        "depth_rows":sum(v["matched_depth_rows"] for v in result.values()),"results":result}
    (d/"private-fits.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    rows=[row for case in result.values() for key,row in case.items() if key!="matched_depth_rows"]
    metrics=set().union(*(row["absolute_difference"] for row in rows))
    public={key:value for key,value in receipt.items() if key not in ("results","source")}
    public["reference_generation"]=json.loads((d/"NATIVE-REFERENCES.json").read_text())["generation"]
    public["compare_modes"]=["site","self","best"]
    public["summary_fields"]=sum(row["columns"] for row in rows)
    public["exact_displayed_summary_fields"]=sum(row["exact_literal_fields"] for row in rows)
    public["max_abs_displayed_difference"]={k:max(row["absolute_difference"].get(k,0) for row in rows) for k in sorted(metrics)}
    public["both_versions_found_primary_on_pure_primary"]=all(result[f"{v}-0-best"]["bestSM"]["best_or_self_declared_primary"] for v in ("1.1.1","1.1.3"))
    public["both_versions_discriminate_pure_donor_swap"]=all(result[f"{v}-100-self"]["selfSM"]["chipmix"]>0.99 and
        result[f"{v}-100-self"]["selfSM"]["freemix"]<0.01 for v in ("1.1.1","1.1.3"))
    public["positive_self_chipmix_at_all_three_nonzero_mixture_levels"]=all(result[f"{v}-{p}-self"]["selfSM"]["chipmix"]>0.05 for v in ("1.1.1","1.1.3") for p in (10,25,50))
    (d/"NATIVE-CONTROLS.json").write_text(json.dumps(public,indent=2,allow_nan=False)+"\n")
    print("Matched native and original cases:",len(result))


def archive(d, jar, destination):
    destination.mkdir(parents=True,exist_ok=True)
    pkg=sha(jar)
    summary=json.loads((d/"private-fits.json").read_text())
    if summary["jar_sha256"] != pkg:
        raise ValueError("Retained results belong to a different package")
    batch=d/("output-"+pkg[:16])
    members=[d/"NATIVE-CONTROLS.json",d/"private-fits.json", d/"input-provenance.json", d/"NATIVE-REFERENCES.json"]
    for pct in FRACTIONS:
        for suffix in [".bam",".bam.bai"]:
            members.append(d/"mixtures"/f"p{pct}{suffix}")
    for case in summary["results"]:
        root=batch/case
        members.extend(root.glob("upstream.*"))
        members.extend((root/"java").glob("*"))
    for version in summary["no_observations"]:
        root=batch/("empty-"+version)
        members.extend(root.glob("stock.*"))
        members.extend((root/"native").glob("*"))
    files={str(p.relative_to(d)):p for p in sorted(members) if p.is_file()}
    logical={name:{"sha256":sha(p),"bytes":p.stat().st_size} for name,p in files.items()}
    canonical={logical[name]["sha256"]:p for name,p in files.items()}
    result=destination/("public-exome-mixture-fits-"+pkg[:16]+".zip")
    if result.exists():
        raise ValueError("Choose a fresh private archive destination")
    with zipfile.ZipFile(result,"x",zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for digest,p in sorted(canonical.items()):
            z.write(p,"payload/"+digest)
        z.writestr("manifest.json",json.dumps(logical,sort_keys=True,indent=2)+"\n")
    with zipfile.ZipFile(result) as z:
        restored=json.loads(z.read("manifest.json"))
        if restored!=logical or len(z.namelist())!=len(canonical)+1:
            raise ValueError("Archive identity mismatch")
        for digest,p in canonical.items():
            with z.open("payload/"+digest) as stream:
                if hashlib.file_digest(stream,"sha256").hexdigest()!=digest:
                    raise ValueError("Incomplete archive readback")
    out={"sha256":sha(result),"bytes":result.stat().st_size,"members":len(canonical)+1,
         "verified_members":len(canonical)+1,"logical_files":len(logical),"complete_readback":True,
         "package_sha256":pkg,"verified_mixture_bams":len(FRACTIONS),"verified_mixture_indexes":len(FRACTIONS),
         "native_original_comparisons":summary["pairwise_direct_native_comparisons"],
         "archive_name":result.name,"storage":"Authorized Linux host private analyses/verifybamid-mixtures-20261213 directory",
         "restore":"Read manifest.json and copy payload/<sha256> to each recorded relative path."}
    (d/"NATIVE-ARCHIVE.json").write_text(json.dumps(out,indent=2)+"\n")
    print("Verified private archive members:",out["verified_members"],"bytes:",out["bytes"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=["prepare","mix","compare","archive"])
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--vcf", type=Path); ap.add_argument("--bam", type=Path); ap.add_argument("--fasta", type=Path)
    ap.add_argument("--jar", type=Path); ap.add_argument("--runtimes", type=Path)
    ap.add_argument("--destination",type=Path)
    args = ap.parse_args()
    d = args.work.resolve()
    if args.action == "prepare":
        prepare(d, args.vcf.resolve(), args.bam.resolve(), args.fasta.resolve())
    elif args.action == "mix":
        mix(d)
    elif args.action == "compare":
        compare(d,args.jar.resolve(),args.runtimes.resolve())
    else:
        archive(d,args.jar.resolve(),args.destination.resolve())


if __name__ == "__main__":
    main()
