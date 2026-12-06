"""Compare native CRUK-CI release 1.0 tables to the three pinned original R programs."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
import shlex
from pathlib import Path
import subprocess

REV = "48e81e68c12eac2e161b5fda80a6fbfed77eb709"
SOURCES = {
    "add_pileup_allele_fractions.R": "422601ab51dda1261ae88e1448bb4ac59288e3d131046b91a7d70d4d8fb13a45",
    "apply_background_noise_filters.R": "1ce36ea1e04430be5b1dbb8891385b8b97303bc2b949105361f822cb3878a635",
    "summarize_variants.R": "9dd1bd34e678eeec9bd6ec2332f252cb00ecbbf95fdb9d65a4f37d7609ff25ce",
}
OPS = ("pileup-fractions", "apply-noise", "replicate-confidence")
KEY = ["Sample","Amplicon","Chromosome","Position","Ref","Alt"]
PKEY = ["Amplicon","Chromosome","Position","Ref","Alt"]
VAR = ["ID",*KEY,"Specific","Filters","Quality","Depth","Alt depth","Allele fraction","Multiallelic","Comment"]
PILE = ["ID","Amplicon","Chromosome","Position","Reference base","A count","C count","G count","T count","Depth"]
PCOLS = ["Depth (pileup)","Alt depth (pileup)","Allele fraction (pileup)"]
NOISE = ["Position noise threshold","Library noise threshold"]
THRESH = "Allele fraction threshold"


def sha(path):
    with path.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def read(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        return list(r.fieldnames), list(r)


def put(path, cols, rows):
    with path.open("w",encoding="utf-8",newline="") as h:
        w = csv.writer(h,delimiter="\t",lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)
    return path


def controls(d):
    # One locus in two libraries, another allele and an unmatched indel/identifier.
    calls = [
        ["R1","S","amp","chr1","012","A","C","yes","PASS","19","9","5",".1","FALSE","literal note"],
        ["R2","S","amp","chr1","012","A","C","yes","PASS","23","100","10",".02","FALSE","second"],
        ["R1","S","amp","chr1","012","A","G","yes","bias","11","100","6",".05","TRUE","tri"],
        ["R1","S","amp","chr1","12","A","C","no","PASS","31","200","7",".1","FALSE","distinct"],
        ["R1","S","amp","chr1","17","A","AT","yes","PASS","51","400","8",".1","FALSE","indel"],
        ["R1","S","amp","chr1","20","T","G","no","","95","999","9",".0","FALSE","unknown filters"],
        ["R3","S2","amp","chr1","20","T","G","yes","bias","88","","9",".0","TRUE","false and missing"],
        ["R4","S3","amp","chr1","200","C","A","yes","PASS","86","900","3",".0","FALSE","zero by zero"],
        ["R5","S4","amp","chr1","200","C","A","yes","PASS","86","900","6",".0","FALSE","positive by zero"],
    ]
    variants = put(d/"variants.tsv",VAR,calls)
    counts = put(d/"counts.tsv",PILE,[
        ["R1","amp","chr1","012","A",90,3,7,0,100],
        ["R1","amp","chr1","012","A",80,12,8,0,100],
        ["R2","amp","chr1","012","A",98,2,0,0,100],
        ["R1","amp","chr1","12","A",8,2,0,0,10],
        ["R1","amp","chr1","20","T",0,0,1,9,10],
        ["R4","amp","chr1","200","C",0,0,0,0,0],
        ["R5","amp","chr1","200","C",1,0,0,0,0],
    ])
    pos = put(d/"position.tsv",[*PKEY,THRESH,"Position source"],[
        ["amp","chr1","012","A","C",".03","p1"],["amp","chr1","012","A","C",".05","p2"],
        ["amp","chr1","012","A","G",".10","p3"],["amp","chr1","20","T","G","1","p4"],
    ])
    lib = put(d/"library.tsv",["ID","Ref","Alt",THRESH,"Library source"],[
        ["R1","A","C",".03","l1"],["R1","A","C",".05","l2"],
        ["R2","A","C",".01","l3"],["R1","A","G",".07","l4"],["R1","T","G",".2","l5"],
    ])
    # Full original summary can only pivot one row per library/allele. Test separately
    # from the duplicate-key controls above. Every observation remains independently visible.
    confidence = put(d/"confidence-input.tsv",[*VAR,*PCOLS,*NOISE],[
        [*c,100,5,.05,.03,.01] for c in calls
    ])
    return variants,counts,pos,lib,confidence


def compare(reference, observed, numbers):
    rh, rr = read(reference)
    nh, nr = read(observed)
    assert rh == nh and len(rr) == len(nr), (reference, rh, nh, len(rr), len(nr))
    err, numeric, text = 0.,0,0
    for i,(a,b) in enumerate(zip(rr,nr)):
        for c in rh:
            x,y = a[c],b[c]
            if c in numbers and x and y:
                nx,ny = float(x),float(y)
                delta = abs(nx-ny) if math.isfinite(nx) and math.isfinite(ny) else 0
                assert nx==ny or math.isclose(nx,ny,abs_tol=1e-15,rel_tol=1e-15), (i,c,x,y)
                err=max(err,delta)
                numeric+=1
            else:
                assert x==y, (i,c,x,y)
                text+=1
    return dict(rows=len(rr),columns=len(rh),ordered_keys_and_fields_equal=True,numeric_cells=numeric,
                text_or_missing_cells=text,maximum_absolute_error=err)


def locate(d,name):
    found=list(d.rglob(name))
    if len(found)!=1:
        raise ValueError(f"Expected one {name} in {d}, found {len(found)}")
    return found[0]


def invoke(cmd, log):
    with log.open("wb") as f:
        p=subprocess.run([str(c) for c in cmd],stdout=f,stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(f"Exit {p.returncode} in {log}: {log.read_text(errors='replace')[-3000:]}")


def compare_case(a, directory, inputs):
    directory.mkdir()
    originals=[a.source/name for name in SOURCES]
    def r(script, *opts, label):
        base=[a.guest,"Rscript"] if a.guest else [a.rscript]
        invoke([*base,"--vanilla",script,*opts],directory/(label+".r.log"))
    def native(op, args, filename):
        new=directory/(op+"-packaged")
        invoke([a.java,"-jar",a.jar,"ampliconseq",op,*args,"--out",new],directory/(op+".java.log"))
        return locate(new,filename)
    variants,counts,positions,libraries,confidence=inputs
    variants,counts,positions,libraries=map(Path,(variants,counts,positions,libraries))
    panel={}
    original=directory/"original-fractions.tsv"
    opt=["--variants",variants,"--pileup-counts",counts]
    r(originals[0],*opt,"--output",original,label="fractions")
    observed=native(OPS[0],opt,"variants.tsv")
    panel["pileup_fractions"]=compare(original,observed,set(PCOLS))
    _, fractions=read(original)
    panel["pileup_fractions"]["matched_calls"]=sum(row["Depth (pileup)"]!="" for row in fractions)
    filtered=directory/"original-filtered.tsv"
    opt=["--variants",original,"--position-thresholds",positions,"--library-thresholds",libraries]
    r(originals[1],*opt,"--output",filtered,label="noise")
    observed=native(OPS[1],opt,"variants.tsv")
    panel["apply_noise"]=compare(filtered,observed,{PCOLS[-1],*NOISE})
    _, marked=read(filtered)
    panel["apply_noise"]["position_noise_rows"]=sum("position_noise" in row["Filters"].split(",") for row in marked)
    panel["apply_noise"]["library_noise_rows"]=sum("library_noise" in row["Filters"].split(",") for row in marked)
    confidence=Path(confidence) if confidence else filtered
    _, calls=read(confidence)
    chroms=list(dict.fromkeys(r["Chromosome"] for r in calls if r["Chromosome"]))
    fai=directory/"reference.fai"
    fai.write_text("".join(f"{c}\t1\t0\t1\t2\n" for c in chroms))
    annotation=put(directory/"annotations.tsv",PKEY[1:],[])
    primer=put(directory/"offsets.tsv",[*PKEY,"Offset from primer end"],[])
    prefix=directory/"summary"
    args=["--variants",confidence,"--blacklist",annotation,"--offset-from-primer-end-annotations",primer,
          "--other-annotations",annotation,"--reference-sequence-index",fai,"--output-prefix",prefix]
    r(originals[2],*args,label="summary")
    # Re-evaluate the pinned script through the assignment of confidence. The last
    # select(), which drops two already-computed counters, is omitted from this
    # additional diagnostic. Compare final unmodified summary labels independently.
    probe=directory/"counts-oracle.R"
    body=originals[2].read_text()
    head,tail=body.split("  select(!c(ConfidentCount, ReplicateCount))",1)
    assert head.endswith(" %>%\n") and "# collapse/condense" in tail
    probe.write_text(head[:-5]+ "\nwrite_tsv(confidence, paste0(output_prefix, '.counts.tsv'), na='')\n")
    r(probe,*args,label="summary-counters")
    native_file=native(OPS[2],["--variants",confidence],"confidence.tsv")
    panel["replicate_confidence"]=compare(directory/"summary.counts.tsv",native_file,set())
    _,table=read(native_file)
    predicted={tuple(t[c] for c in KEY):t["Confidence"] for t in table}
    _,full=read(directory/"summary.txt")
    assert {tuple(t[c] for c in KEY):t["Confidence"] for t in full}==predicted
    panel["replicate_confidence"].update(original_wide_summary_rows=len(full),all_wide_labels_equal=True,
                                       confidence_classes=dict(Counter(t["Confidence"] or "undefined" for t in table)))
    return panel


def text_control(a, d):
    d.mkdir()
    calls=put(d/"variants.tsv",["ID",*PKEY,"Note"],[[" L ","amp","1","1","C","A","  quoted\tcell  "]])
    piles=put(d/"counts.tsv",PILE,[["L","amp","1","1","C",3,7,0,0,10]])
    opts=["--variants",calls,"--pileup-counts",piles]
    orig=d/"original.tsv"
    r=[a.guest,"Rscript"] if a.guest else [a.rscript]
    invoke([*r,"--vanilla",a.source/"add_pileup_allele_fractions.R",*opts,"--output",orig],d/"source.log")
    invoke([a.java,"-jar",a.jar,"ampliconseq",OPS[0],*opts,"--out",d/"native"],d/"java.log")
    native=locate(d/"native","variants.tsv")
    header,rows=read(native)
    raw=orig.read_text().splitlines()[1].split("\t")
    assert raw==["L","amp","1","1","C","A","quoted","cell","10","3","0.3"]
    assert len(rows)==1 and rows[0]["ID"]=="L" and rows[0]["Note"]=="quoted\tcell"
    assert rows[0]["Allele fraction (pileup)"]=="0.3"
    return {"original_columns":len(read(orig)[0]),"literal_original_row_fields":len(raw),
            "native_columns":len(header),"surrounding_space_trimmed_in_both":True,
            "native_preserves_embedded_tab_in_one_quoted_field":True}


def task_inputs(work):
    """Read the actual path arguments from three completed original Nextflow tasks."""
    arguments={}
    for path in work.glob("*/*/.command.sh"):
        code=path.parent/".exitcode"
        if not code.is_file() or code.read_text().strip()!="0":
            continue
        text=path.read_text().replace("\\\n"," ")
        for line in text.splitlines():
            if not line.lstrip().startswith(tuple(SOURCES)):
                continue
            tokens=shlex.split(line,comments=True)
            if not tokens or tokens[0] not in SOURCES:
                continue
            name=tokens[0]
            if name in arguments:
                raise ValueError(f"Multiple completed {name} tasks; use --real-inputs to select a run")
            wanted={"--variants","--pileup-counts","--position-thresholds","--library-thresholds"}
            arguments[name]={key:(path.parent/tokens[i+1]).resolve(strict=True) for i,key in enumerate(tokens) if key in wanted}
    if set(arguments)!=set(SOURCES):
        raise ValueError("Require the completed add-pileup, apply-noise and summarize tasks from a single original run")
    a,b,c=[arguments[k] for k in SOURCES]
    return a["--variants"],a["--pileup-counts"],b["--position-thresholds"],b["--library-thresholds"],c["--variants"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",required=True,type=Path,help="The original release's bin directory")
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--guest",type=Path,help="The deployed release image's exec launcher")
    group.add_argument("--rscript",type=Path)
    parser.add_argument("--java",default="java")
    parser.add_argument("--jar",required=True,type=Path)
    parser.add_argument("--work",required=True,type=Path,help="Fresh private comparison output")
    parser.add_argument("--receipt",required=True,type=Path)
    study=parser.add_mutually_exclusive_group()
    study.add_argument("--real-work",type=Path,help="Work directory from one successful original Nextflow run")
    study.add_argument("--real-inputs",type=Path,help="JSON with variants,pileup_counts,position_thresholds,library_thresholds and optional confidence_variants paths")
    parser.add_argument("--whole-work",type=Path,help="Also check all tables from another complete original library cohort")
    a=parser.parse_args()
    a.source=a.source.resolve()
    a.jar=a.jar.resolve()
    assert all(sha(a.source/n)==s for n,s in SOURCES.items())
    a.work=a.work.resolve()
    a.work.mkdir()
    fixture=a.work/"inputs"
    fixture.mkdir()
    result={"status":"SOURCE_CONTROLS_PASS","jar_sha256":sha(a.jar),"release":"1.0","source_commit":REV,
            "source_sha256":SOURCES,"cases":{"discriminating":compare_case(a,a.work/"discriminating",controls(fixture))}}
    result["quoted_tab_output"]=text_control(a,a.work/"text-control")
    if a.real_inputs or a.real_work:
        if a.real_work:
            inp=task_inputs(a.real_work)
        else:
            manifest=json.loads(a.real_inputs.read_text())
            keys=["variants","pileup_counts","position_thresholds","library_thresholds"]
            inp=[manifest[k] for k in keys]+[manifest.get("confidence_variants")]
        observed=compare_case(a,a.work/"observed",inp)
        assert observed["pileup_fractions"]["matched_calls"]>0 and observed["replicate_confidence"]["rows"]>0
        result["cases"]["observed"]=observed
        result["status"]="PASS"
    if a.whole_work:
        if result["status"]!="PASS":
            parser.error("--whole-work requires the primary --real-work or --real-inputs")
        result["cases"]["observed_whole_libraries"]=compare_case(a,a.work/"observed-whole",task_inputs(a.whole_work))
    with a.receipt.open("x") as handle:
        json.dump(result,handle,indent=2,allow_nan=False)
        handle.write("\n")


if __name__=="__main__":
    main()
