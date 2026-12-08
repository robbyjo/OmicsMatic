"""Compare the native metilene prepare and filter operations to the pinned Perl scripts on human WGBS.
Inputs are local. No data is uploaded by this verifier. Use a fresh directory as --out.
"""
import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def check(command, log, expected=0):
    p = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=600)
    log.write_bytes(p.stdout)
    if p.returncode != expected:
        raise RuntimeError(f"{log.name}: expected {expected}, got {p.returncode}: " + p.stdout.decode(errors="replace")[-1500:])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "source", "human", "calls", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir()
    source = args.source.resolve()
    scripts = {script: digest(source / script) for script in ("metilene_input.pl","metilene_output.pl","metilene_output.R")}
    assert scripts == {"metilene_input.pl":"8a7ce426e184b2891be2147ade297b194afb7771e8cd0e8d134809f620ba1bf2",
                       "metilene_output.pl":"b97050bd42f10d426c37f1f910074ea02f732a18401c07fe80ba1a3528faf19d",
                       "metilene_output.R":"5e20eb7cc1c0c22f0fcf70137c72a7e615d40066b496b084f34391edbae55616"}
    jar = args.jar.resolve()
    tool = ["java","-jar",jar,"metilene"]
    inputs = args.human.resolve()
    names = ["tumor_C1","tumor_C2","tumor_C3","normal_N1","normal_N2","normal_N3"]
    panel = [inputs / "sample-calls" / (name+".bedGraph") for name in names]
    receipts = {"status":"PASS","jar_sha256":digest(jar),"source_scripts_sha256":scripts,
                "measured_source":"bsseqData BS.cancer.ex, Hansen et al., paired colorectal tumor/normal WGBS on chromosome 22",
                "bedtools":subprocess.check_output(["bedtools","--version"],text=True).strip(),"prepare":{},"filter":{}}

    def prepare(tag, paths, ids, groups):
        dest = out / (tag+"-manifest.tsv")
        dest.write_text("sample\tgroup\tbedgraph\n" + "".join(f"{s}\t{g}\t{f}\n" for s,g,f in zip(ids,groups,paths)))
        ga = [f for f,g in zip(paths,groups) if g == "tumor"]
        gb = [f for f,g in zip(paths,groups) if g == "normal"]
        original = out/(tag+"-original.tsv")
        check(["perl",source/"metilene_input.pl","--in1",",".join(map(str,ga)),"--in2",",".join(map(str,gb)),
               "--h1","tumor","--h2","normal","-b",shutil.which("bedtools"),"--out",original],out/(tag+"-perl.log"))
        packaged = out/(tag+"-java")
        check(tool+["prepare","--samples",dest,"--group-a","tumor","--group-b","normal","--scale","fraction","--out",packaged],out/(tag+"-java.log"))
        actual = packaged/"matrix.tsv"
        original_rows = list(csv.reader(original.open(),delimiter="\t"))
        assert original_rows and original_rows[0] == ["chrom","pos"]+["tumor"]*len(ga)+["normal"]*len(gb)
        assert original.read_bytes() == actual.read_bytes(), tag
        return {"samples":len(ids),"sites_or_union_intervals":len(original_rows)-1,
                "missing_cells":sum(row[2:].count("NA") for row in original_rows[1:]),"exact_file_sha256":digest(actual),
                "input_sha256":[digest(f) for f in paths]}
    receipts["prepare"]["sparse_human"] = prepare("sparse",panel,names,["tumor"]*3+["normal"]*3)
    control = out/"boundary-input";control.mkdir()
    a = control/"a.bedGraph"; b = control/"b.bedGraph"
    a.write_text("chr1\t0\t4\t0.2000\nchr10\t4\t6\t0\nchr2\t0\t2\t1\n")
    b.write_text("chr1\t1\t3\t0.8\nchr1\t4\t5\t0.8\nchr2\t1\t5\t0\n")
    receipts["prepare"]["interval_boundaries"] = prepare("boundary",[b,a],["b","a"],["normal","tumor"])
    # Additional complete coverage constructed from separate measured loci in the same published cohort.
    complete = list(csv.reader((inputs/"small.tsv").open(),delimiter="\t"))
    complete_files = [control/(n+".bedGraph") for n in names]
    for idx, f in enumerate(complete_files):
        with f.open("w") as w:
            for row in complete[1:]:
                assert row[2+idx] != "NA"
                w.write(f"{row[0]}\t{int(row[1])-1}\t{row[1]}\t{row[2+idx]}\n")
    receipts["prepare"]["complete_human"] = prepare("complete",complete_files,names,["tumor"]*3+["normal"]*3)

    for mode in ("discover", "regions", "cpg"):
        calls = args.calls.resolve()/(mode+"-default.tsv")
        if mode == "regions":
            assert digest(calls) == "2199c3cc0215be3bebeb347b73047725eb8477d654750caa939f0805798d8801", "Use corrected integer-coordinate BED calls"
        rows = list(csv.reader(calls.open(),delimiter="\t"))
        assert rows
        for tag,q,d,c,l in [("default",".05",".1",10,0),("inclusive","1.01","0",1,0)]:
            name = mode+"-"+tag
            original = out/(name+"-original")
            cmd = ["perl",source/"metilene_output.pl","-q",calls,"-o",original,"-a","tumor","-b","normal",
                   "-p",q,"-d",d,"-c",c,"-l",l]
            expected = [r for r in rows if float(r[3])<float(q) and abs(float(r[4]))>=float(d)
                        and int(r[5])>=c and int(r[2])-int(r[1])>=l]
            proc = subprocess.run(list(map(str,cmd)),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300)
            (out/(name+"-perl.log")).write_bytes(proc.stdout)
            rf = Path(str(original)+"_qval."+q+".out")
            rb = Path(str(original)+"_qval."+q+".bedgraph")
            if proc.returncode:
                raise RuntimeError(f"{name}: original Perl/R exit {proc.returncode}: "+proc.stdout.decode(errors="replace")[-900:])
            packaged = out/(name+"-java")
            check(tool+["filter","--calls",calls,"--max-q",q,"--min-difference",d,"--min-cpgs",c,
                        "--min-length",l,"--out",packaged],out/(name+"-java.log"))
            assert (packaged/"filtered.tsv").read_bytes()==rf.read_bytes(), name
            assert (packaged/"differences.bedGraph").read_bytes()==rb.read_bytes(), name
            stats=list(csv.DictReader((packaged/"summary.tsv").open(),delimiter="\t"))[0]
            assert int(stats["retained"])==len(expected) and int(stats["tested"])==len(rows)
            assert int(stats["higher_in_a"])==sum(float(r[4])>0 for r in expected)
            assert int(stats["lower_in_a"])==sum(float(r[4])<0 for r in expected)
            receipts["filter"][name]={"compared":len(rows),"retained":len(expected),"original_wrapper_exit":proc.returncode,
                 "original_pdf_written":Path(str(original)+"_qval."+q+".pdf").is_file(),
                 "filtered_sha256":digest(rf),"differences_sha256":digest(rb),"source_calls_sha256":digest(calls)}
    (out/"NATIVE-COMPARISON.json").write_text(json.dumps(receipts,indent=2)+"\n")


if __name__=="__main__":
    main()
