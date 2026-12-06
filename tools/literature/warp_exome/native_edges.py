"""Recheck WARP's signed coordinates, overlap multiplicity, shard balance and fitted contamination edge cases."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
import textwrap
from zipfile import ZipFile

HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:100\n@SQ\tSN:chr1\tLN:100\n"
CALLING = "chr1\t32\t32\t+\ttail\nchr2\t10\t19\t-\ty\nchr2\t24\t26\t-\tz\nchr2\t3\t13\t+\tx\nchr1\t11\t25\t-\tb\n"
TARGETS = "chr1\t1\t5\t+\tfirst\nchr1\t11\t20\t+\ta\nchr1\t11\t20\t-\tb\nchr1\t20\t25\t+\tc\n"
BED = "chr1\t0\t1\tA\tC\nchr1\t9\t10\tA\tC\nchr1\t10\t11\tG\tC\nchr1\t19\t20\tA\tT\nchr1\t20\t21\tA\tT\nchr1\t25\t26\tA\tT\nchr2\t10\t11\tG\tC\n"


def digest(path):
    h = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def original_commands(jar):
    """Read actual task commands embedded in the source-locked release archives."""
    by_release = {}
    with ZipFile(jar) as pkg:
        for version in ("3.0.0", "3.0.4"):
            with ZipFile(BytesIO(pkg.read("org/jlinalg/omics/warp-exome/" + version + ".zip"))) as ref:
                ops = {}
                for task, wdl in (("ScatterIntervalList","Utilities"), ("GenerateSubsettedContaminationResources","BamProcessing"),
                                  ("CheckContamination","BamProcessing")):
                    code = ref.read("tasks/broad/" + wdl + ".wdl").decode().split("task " + task + " {",1)[1]
                    script = textwrap.dedent(code.split("command <<<",1)[1].split(">>>",1)[0]).strip()
                    if task == "CheckContamination":
                        script = script[script.index("python3 <<CODE"):]
                    ops[task] = script
                by_release[version] = ops
    assert by_release["3.0.0"] == by_release["3.0.4"]
    return by_release["3.0.0"]


def substitute(script, values):
    return re.sub(r"~\{(\w+)\}", lambda m: values[m[1]], script)


def run(command, cwd):
    return subprocess.run(command,cwd=cwd,capture_output=True,text=True)


def main(args,d):
    ops = original_commands(args.jar)
    native_base = [args.java, "-jar", str(args.jar), "warp-exome"]
    ref = {"producer_sha256":digest(args.jar), "picard_sha256":digest(args.picard), "bedtools_sha256":digest(args.bedtools),
           "wdl_release_commands_identical":["3.0.0","3.0.4"], "scatter":{}, "resources":{}, "contamination":{}}
    for name,seq,n,band,expected in (("overflow",CALLING,3,10,3),("indivisible","chr1\t5\t99\t-\tsingle\n",6,0,1),
                                      ("empty","",6,0,0),("single-request","chr1\t5\t99\t-\tsingle\n",1,0,None)):
        case=d/("scatter-"+name);case.mkdir()
        (case/"in.interval_list").write_text(HEADER+seq)
        script=ops["ScatterIntervalList"].replace("/usr/gitc/picard.jar",shlex.quote(str(args.picard)))
        script=script.replace("java -Xms1000m",shlex.quote(args.picard_java)+" -Xms1000m")
        orig=run(["bash","-c",substitute(script,dict(scatter_count=str(n),break_bands_at_multiples_of=str(band),interval_list="in.interval_list"))],case)
        cmd=run(native_base+["scatter","--intervals","in.interval_list","--scatter-count",str(n),"--break-bands",str(band),"--out","native"],case)
        result=ref["scatter"][name]={"original_exit":orig.returncode,"native_exit":cmd.returncode}
        if expected is None:
            assert orig.returncode != 0 and cmd.returncode == 2 and not (case/"native/out").exists()
            continue
        assert orig.returncode==cmd.returncode==0,(orig.stderr,cmd.stderr)
        def shard_rows(root):
            return {str(f.relative_to(root)):[r for r in f.read_text().splitlines() if not r.startswith("@PG\t")]
                    for f in sorted(root.glob("out/*/*.interval_list"))}
        observed=shard_rows(case/"native")
        assert observed==shard_rows(case) and len(observed)==expected
        result.update(files=expected,all_paths_dictionary_and_rows_equal=True,
                      covered_bases=[sum(int(r.split("\t")[2])-int(r.split("\t")[1])+1 for r in rows if not r.startswith("@")) for rows in observed.values()])
    for name,intervals,success in (("touching-and-duplicates",TARGETS,True),("zero-overlaps","chr1\t1\t100\t+\tfirst\n",False)):
        case=d/("resources-"+name);case.mkdir()
        (case/"targets").write_text(HEADER+intervals)
        (case/"ref.bed").write_text(BED)
        (case/"ref.UD").write_text("001\t-0.1\nb\n002.0\t-0.10\nd\ne\nf\ng\n")
        (case/"ref.mu").write_text("a\nb\nc\nd\ne\nf\ng\n")
        values={"target_interval_list":"targets","target_overlap_counts":"target_overlap_counts.txt"}
        for key,end in (("bed","bed"),("ud","UD"),("mu","mu")):
            values["contamination_sites_"+key]="ref."+end
            values["output_"+key]="panel.ref."+end
        script=substitute(ops["GenerateSubsettedContaminationResources"],values).replace("/app/bedtools",shlex.quote(str(args.bedtools)))
        orig=run(["bash","-c",script],case)
        cmd=run(native_base+["contamination-resources","--targets","targets","--sites-bed","ref.bed","--sites-ud","ref.UD",
                             "--sites-mu","ref.mu","--bait-set","panel","--out","native"],case)
        result=ref["resources"][name]={"original_exit":orig.returncode,"native_exit":cmd.returncode}
        if success:
            assert orig.returncode==cmd.returncode==0,(orig.stderr,cmd.stderr)
            names=["target_overlap_counts.txt","panel.ref.UD","panel.ref.mu","panel.ref.bed"]
            assert all((case/k).read_bytes()==(case/"native"/k).read_bytes() for k in names)
            counts=[int(x) for x in (case/names[0]).read_text().splitlines()]
            assert counts==[0,0,2,3,1,0,0]
            result.update(files_byte_identical=names,source_site_overlap_counts=counts)
        else:
            assert orig.returncode!=0 and cmd.returncode==2 and not (case/"native/panel.ref.UD").exists()
    for name,rows in (("above-one","0\t-3\t0.9\n"),("zero-likelihood","0\t0\t0.2\n"),
                      ("multiple","1\t2\t0.2\n3\t4\t0.1\n"),("empty","")):
        case=d/("contamination-"+name);case.mkdir()
        (case/"S.selfSM").write_text("FREELK0\tFREELK1\tFREEMIX\n"+rows)
        script=substitute(ops["CheckContamination"],{"output_prefix":"S","contamination_underestimation_factor":"0.75"})
        orig=run(["bash","-c",script],case)
        cmd=run(native_base+["contamination","--self-sm","S.selfSM","--out","native"],case)
        result=ref["contamination"][name]={"original_python_exit":orig.returncode,"native_exit":cmd.returncode}
        complete=orig.returncode==0 and len(orig.stdout.split())==1
        if complete:
            adjusted=float(orig.stdout.strip())
            assert cmd.returncode==0 and float((case/"native/contamination.txt").read_text())==adjusted==1.2
            result["matched_contamination"]=adjusted
        else:
            assert cmd.returncode==2 and not (case/"native/contamination.txt").exists()
            result["original_scalar_output_available"]=False
    return dict(status="PASS",**ref)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--picard",type=Path,required=True)
    p.add_argument("--bedtools",type=Path,required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--picard-java",default="java")
    args=p.parse_args()
    args.jar,args.picard,args.bedtools=[x.resolve() for x in (args.jar,args.picard,args.bedtools)]
    with tempfile.TemporaryDirectory(prefix="warp-native-qualification-") as temp:
        result=main(args,Path(temp))
    print(json.dumps(result,indent=2))
