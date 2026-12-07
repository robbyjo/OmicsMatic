"""Run the frozen eQTLEnrichment v1.0 workflow on supplied, scored human annotation intervals."""
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path.cwd()
PIN = "b04a2a1aaf4c5a2a811347289981e217579d239b"
MANAGED = Path.home() / ".local/opt/omicsmatic/eqtl-enrichment/1.0"
REFS = {"partition":"PartitionCombined.bed", "chrom-sizes":"GRCh38_EBV.chrom.sizes.tsv",
        "tss":"CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed6"}
SOURCE_R = ["data.table","dplyr","tidyr","stringr","readr","ggplot2","forcats","plyr","optparse"]
SPECIAL = {"", "NA", "NaN", "Inf", "-Inf"}
ENR = {"GTExTissue","Biosample","enrichment","CI_enr_low","CI_enr_high","SE_log_enr","p_adjust_enr"}
RECALL = {"GTExTissue","Biosample","total.variants","nVariantGenePairsOverlappingEnhancers",
          "nVariantsOverlappingEnhancersCorrectGene","recall.total","recall.linking","correctGene.ifOverlap"}
COUNTS = {"total.variants","nVariantGenePairsOverlappingEnhancers","nVariantsOverlappingEnhancersCorrectGene",
          "nVariantsOverlappingEnhancers","nVariantsGTExTissue","nCommonVariants","nCommonVariantsOverlappingEnhancers"}


class Unavailable(Exception):
    pass


def file(path):
    path = Path(path)
    if not path.exists():
        raise Unavailable("Missing file "+str(path))
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError("Expected a nonempty regular file: "+str(path))
    return path.resolve()


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_source(source):
    for line in (ROOT/"source-blobs.tsv").read_text().splitlines():
        expected,name = line.split("\t")
        p = file(source/name)
        content = p.read_bytes()
        actual = hashlib.sha1(("blob "+str(len(content))+"\0").encode()+content).hexdigest()
        if actual != expected:
            raise Unavailable("Incompatible eQTLEnrichment source file "+name+". Restore release 1.0 at "+PIN+" or set --source")


def executable(name,env):
    binary = shutil.which(name,path=env["PATH"])
    if not binary:
        raise Unavailable("Cannot find "+name+". Install the upstream executable or select its directory with --bin-dir")
    return binary


def runtime(opts,source):
    if os.name != "posix":
        raise Unavailable("Original eQTLEnrichment requires a Linux/POSIX shell with bedtools. Use a Linux runtime.")
    check_source(source)
    env = os.environ.copy()
    bin_dir = Path(opts.get("bin-dir",MANAGED/"bin"))
    if "bin-dir" in opts and not bin_dir.is_dir():
        raise Unavailable("Missing --bin-dir "+str(bin_dir))
    if bin_dir.is_dir():
        env["PATH"] = str(bin_dir)+os.pathsep+env.get("PATH","")
    if "r-library" in opts:
        if not Path(opts["r-library"]).is_dir():
            raise Unavailable("Missing R library directory "+opts["r-library"])
        env["R_LIBS_USER"] = opts["r-library"]
    for tool in ("bash","bedtools","csvtk","Rscript","gzip","zcat","awk","sed","sort","uniq","cut","wc","cat"):
        executable(tool,env)
    snake = executable(opts.get("snakemake","snakemake"),env)
    def version(args):
        proc = subprocess.run(args,capture_output=True,text=True,env=env)
        if proc.returncode:
            raise Unavailable("Runtime check failed: "+" ".join(args[:2])+". "+(proc.stderr or proc.stdout)[-600:])
        return proc.stdout.strip()
    versions = {"snakemake":version([snake,"--version"]), "bedtools":version(["bedtools","--version"]),
                "csvtk":version(["csvtk","version"])}
    if not versions["snakemake"].startswith("7."):
        raise Unavailable("Require Snakemake 7 for the original release. Found "+versions["snakemake"])
    check = "p<-c("+",".join('"'+x+'"' for x in SOURCE_R)+"); m<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; if(length(m))stop(paste('Install R package(s)',paste(m,collapse=', ')));cat(R.version.string,'\\n');for(s in p)cat(s,as.character(packageVersion(s)),'\\n')"
    versions["R_and_packages"] = version(["Rscript","--vanilla","-e",check]).splitlines()
    return snake,env,versions


def identifier(text,context):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", text):
        raise ValueError(context+" must contain letters, numbers, dots, hyphens or underscores and begin with a letter or number: "+text)
    return text


def rows(path,needed):
    with file(path).open(encoding="utf-8-sig",newline="") as stream:
        reader = csv.DictReader(stream,delimiter="\t")
        header = reader.fieldnames or []
        if len(set(header))!=len(header) or not set(needed)<=set(header):
            raise ValueError("Require unique TSV columns including "+", ".join(needed)+" in "+str(path))
        records = list(reader)
    if not records or any(None in r or None in r.values() for r in records):
        raise ValueError("Empty or uneven TSV "+str(path))
    return records


def methods_table(path):
    cols = ["method","boolean","inverse_predictor","threshold","score_col"]
    methods = {}
    for r in rows(path,cols):
        name = identifier(r["method"],"Method")
        if name in methods or name in {"variants","plots","methods","biosample","GTExTissue","all_matches","AllMatches"}:
            raise ValueError("Duplicate or reserved method "+name)
        score = identifier(r["score_col"],"Score column")
        flags = [r[k].strip().upper() for k in ("boolean","inverse_predictor")]
        if any(x not in ("TRUE","FALSE") for x in flags):
            raise ValueError("Use TRUE or FALSE for boolean and inverse_predictor")
        threshold = float(r["threshold"])
        if not math.isfinite(threshold):
            raise ValueError("Require finite method threshold for "+name)
        methods[name] = [name,*flags,name,threshold,score,"#356C8D","inputs/tss.bed"]
    return methods


def output_tsv(path,header,records):
    with path.open("w",encoding="utf-8",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def is_gzip(p):
    with p.open("rb") as f:
        return f.read(2)==b"\x1f\x8b"


def open_table(p):
    return gzip.open(p,"rt",encoding="utf-8-sig",newline="") if is_gzip(p) else p.open(encoding="utf-8-sig",newline="")


def verify_header(path,required):
    with open_table(path) as f:
        header=f.readline().rstrip("\r\n").lstrip("#").split("\t")
    if len(set(header))!=len(header) or not set(required)<=set(header):
        raise ValueError("Missing or duplicate table columns in "+str(path)+". Require "+", ".join(required))


def prepare(opts,source,work):
    inputs=work/"inputs"
    inputs.mkdir()
    hashes={}
    def stage(path,name):
        p=file(path)
        (inputs/name).symlink_to(p)
        hashes["inputs/"+name]={"sha256":digest(p),"bytes":p.stat().st_size}
        return "inputs/"+name
    efile=file(opts["eqtl"])
    if not is_gzip(efile):
        raise ValueError("The original eQTL table must be gzip-compressed, with the GRCh38 eQTL column header")
    verify_header(efile,("chr","start","end","varID_hg38","gene_hgnc","tissue","pip"))
    eqtl=stage(efile,"eqtl.tsv.gz")
    plain_bg=file(opts["background"])
    if is_gzip(plain_bg):
        raise ValueError("Supply an uncompressed BED4 background for the original workflow")
    bg=stage(plain_bg,"background.bed")
    reference={}
    for key,name in REFS.items():
        raw=file(opts.get(key,source/"resources/genome_annotation"/name))
        if is_gzip(raw):
            raise ValueError("Supply an uncompressed "+key+" reference")
        reference[key]=stage(raw,{"tss":"tss.bed","chrom-sizes":"sizes.tsv","partition":"partition.bed"}[key])
    mp=file(opts["methods"])
    pp=file(opts["predictions"])
    hashes["methods_manifest"]={"sha256":digest(mp),"bytes":mp.stat().st_size}
    hashes["predictions_manifest"]={"sha256":digest(pp),"bytes":pp.stat().st_size}
    methods=methods_table(mp)
    output_tsv(work/"methods.tsv",["method","boolean","inverse_predictor","pred_name_long","threshold","score_col","color","geneUniverse"],methods.values())
    matches={m:[] for m in methods}
    seen=set()
    wide=[]
    for ix,r in enumerate(rows(pp,["biosample","GTExTissue",*methods])):
        bio=identifier(r["biosample"],"Biosample")
        if bio in seen or bio in {"all_matches","AllMatches"}:
            raise ValueError("Duplicate or reserved biosample "+bio)
        seen.add(bio)
        tissues=[identifier(x.strip(),"eQTL tissue") for x in r["GTExTissue"].split(",") if x.strip()]
        if len(tissues)!=len(set(tissues)) or any(t in {"all_matches","AllMatches"} for t in tissues):
            raise ValueError("Duplicate or reserved eQTL tissue in "+bio)
        row=[bio,",".join(tissues)]
        for n,m in enumerate(methods):
            if not r[m]:
                row.append("")
                continue
            path=file(pp.parent/r[m])
            verify_header(path,["chr","start","end","TargetGene",methods[m][5]])
            name="annotations-"+str(ix)+"-"+str(n)+".tsv"+(".gz" if is_gzip(path) else "")
            row.append(stage(path,name))
            matches[m].extend((t,bio) for t in tissues)
        wide.append(row)
    if not all(matches.values()):
        raise ValueError("Every method requires at least one matched tissue and biosample with an annotation file")
    output_tsv(work/"predictions.tsv",["biosample","GTExTissue",*methods],wide)
    ds=[int(x) for x in opts.get("distances-kb","10,100,250,1000").split(",")]
    if not ds or ds!=sorted(set(ds)) or ds[0]<=0 or ds[-1]>=30000:
        raise ValueError("--distances-kb requires strictly increasing positive integers below 30000")
    pip=float(opts.get("pip",0.5))
    alpha=float(opts.get("pvalue",0.05))
    if not 0<=pip<=1 or not 0<alpha<1:
        raise ValueError("--pip must be in [0,1] and --pvalue in (0,1)")
    config={"baseDir":"","outDir":"results","methodsTable":"methods.tsv","predictionsTable":"predictions.tsv",
            "methods":list(methods),"eQTLVariants":eqtl,"bgVariants":bg,"partition":reference["partition"],
            "TSS_reference":reference["tss"],"chrSizes":reference["chrom-sizes"],"distances":ds,"recalls":[0.03,0.05,0.1],
            "thresholdPIP":pip,"thresholdPval":alpha,"nThresholdSteps":int(opts.get("steps",50))}
    (work/"config.json").write_text(json.dumps(config,indent=2)+"\n")
    # Original Snakemake rules resolve conda/script paths relative to workflow/rules,
    # while their shell blocks resolve the same config paths relative to the work directory.
    # Give both lookups the same verified files without interpolating user paths into shell commands.
    workflow=work/"workflow"
    rules=workflow/"rules"
    rules.mkdir(parents=True)
    shutil.copyfile(source/"workflow/Snakefile",workflow/"Snakefile")
    for line in (ROOT/"source-blobs.tsv").read_text().splitlines():
        name=line.split("\t")[1]
        if name.startswith("workflow/rules/"):
            shutil.copyfile(source/name,work/name)
    rule_base=rules/"workflow"
    rule_base.mkdir()
    for part in ("scripts","envs"):
        (workflow/part).symlink_to(source/"workflow"/part,target_is_directory=True)
        (rule_base/part).symlink_to(source/"workflow"/part,target_is_directory=True)
    return config,matches,hashes


def expected_tables(config,matches):
    expected={}
    def add(method,tail,fields,labels=None):
        expected["results/"+method+"/"+tail]=(fields,labels or {})
    bins=list(zip([0]+config["distances"][:-1],config["distances"]))+[(0,30000)]
    for method in config["methods"]:
        for low,high in bins:
            add(method,f"enrichmentTables/enrichmentTable.{low}to{high}Kb.tsv",ENR|{"method","distance_min","distance_max"},
                {"method":method,"distance_min":str(low),"distance_max":str(high)})
        add(method,"enrichmentTables/enrichmentTable.acrossThresholds.tsv.gz",ENR|{"threshold"})
        add(method,"recallTables/recallTable.byDistance.tsv",RECALL|{"method","distance_min","distance_max"},{"method":method})
        add(method,"recallTables/recallTable.acrossThresholds.tsv.gz",RECALL|{"method","threshold"},{"method":method})
        for tissue,bio in matches[method]:
            add(method,f"enrichmentRecallTables/GTExTissue{tissue}.Biosample{bio}.tsv",ENR|RECALL|{"threshold"},
                {"GTExTissue":tissue,"Biosample":bio})
        add(method,"enrichmentRecallTables/AllMatches.tsv",ENR|RECALL|{"threshold"},{"GTExTissue":"all_matches","Biosample":"all_matches"})
    return expected


def validate_table(path,fields,labels):
    path=file(path)
    specials=0
    row_count=0
    estimable=0
    numeric_names=(ENR|RECALL|COUNTS|{"threshold","distance_min","distance_max"})-{"Biosample","GTExTissue"}
    with open_table(path) as stream:
        reader=csv.DictReader(stream,delimiter="\t")
        header=reader.fieldnames or []
        if not fields<=set(header) or len(header)!=len(set(header)):
            raise ValueError("Unexpected original table header in "+path.name+". Required "+", ".join(sorted(fields)))
        for row in reader:
            if None in row or None in row.values() or any(row[col]!=val for col,val in labels.items()):
                raise ValueError("Original result labels disagree or row width differs in "+path.name)
            row_count+=1
            for col in numeric_names.intersection(header):
                if row[col] in SPECIAL:
                    specials+=1
                    continue
                value=float(row[col])
                if not math.isfinite(value):
                    raise ValueError("Unexpected numerical value in "+path.name+" "+col)
                if col in COUNTS and (value<0 or value!=int(value)):
                    raise ValueError("Invalid original count in "+path.name+" "+col)
                if col in ("recall.total","recall.linking","correctGene.ifOverlap","p_adjust_enr") and not 0<=value<=1:
                    raise ValueError("Invalid original probability in "+path.name+" "+col)
                if col in ("enrichment","recall.linking") and value>=0:
                    estimable+=1
    if row_count==0:
        raise ValueError("Original workflow produced a header without scientific results in "+path.name+". Check matched tissues, eligible variants and score thresholds")
    return {"rows":row_count,"columns":header,"nonfinite_or_missing_numeric":specials,"estimable_metrics":estimable,
            "bytes":path.stat().st_size,"sha256":digest(path)}


def upstream_diagnostics():
    # The driver and Snakemake share a combined log. Preserve first distinct original diagnostics.
    messages=[]
    errors=[]
    following=False
    log=ROOT/"runtime.log"
    if not log.is_file():
        return messages,errors
    with log.open(encoding="utf-8",errors="replace") as f:
        for line in f:
            line=line.strip()
            if not line:
                continue
            if line.startswith(("Warning message:", "Warning messages:")):
                following=True
                continue
            if following or line.startswith(("Warning:", "Warning in ", "Warning: ")):
                if line not in messages and len(messages)<8:
                    messages.append(line[:350])
                following=False
            if line.startswith(("Error in rule ", "Error in ", "Error:", "WorkflowError", "RuleException")) and line not in errors:
                errors.append(line[:350])
                if len(errors)>8:
                    errors.pop(0)
    return messages,errors


def run(opts):
    source=Path(opts.get("source",MANAGED/"source")).resolve()
    work=ROOT/"workspace"
    work.mkdir()
    snake,env,versions=runtime(opts,source)
    config,matches,inputs=prepare(opts,source,work)
    targets=expected_tables(config,matches)
    # Put explicit targets before --configfile; Snakemake accepts multiple config files after that option.
    cmd=[snake,*targets,"--snakefile","workflow/Snakefile","--configfile","config.json",
         "--cores",str(opts.get("cores",1)),"--latency-wait","15"]
    print("Running eQTLEnrichment release 1.0 with",len(targets),"statistical targets",flush=True)
    proc=subprocess.run(cmd,cwd=work,env=env)
    diagnostics,errors=upstream_diagnostics()
    warnings=["Original workflow warning: "+msg+". Inspect the associated rule in runtime.log." for msg in diagnostics]
    if warnings:
        (ROOT/"source-warnings.txt").write_text("\n".join(warnings)+"\n",encoding="utf-8")
    if proc.returncode:
        reason=" ".join(errors) if errors else "Consult runtime.log for the original rule and input or dependency error"
        raise ValueError("Snakemake exited "+str(proc.returncode)+". "+reason)
    tables={}
    for target,(fields,labels) in targets.items():
        if not (work/target).is_file():
            raise ValueError("Original workflow did not create "+target)
        tables[target]=validate_table(work/target,fields,labels)
    if not any(r["estimable_metrics"] for r in tables.values()):
        raise ValueError("All original metric tables are unreportable. Check tissue IDs, allele intervals and background overlap")
    sparse=[k for k,v in tables.items() if v["nonfinite_or_missing_numeric"]]
    if sparse:
        warnings.append("Original eQTLEnrichment reported "+str(sum(tables[k]["nonfinite_or_missing_numeric"] for k in sparse))+
                        " missing or nonfinite numeric entries across "+str(len(sparse))+
                        " tables. Inspect denominators, score thresholds and tissue matches before interpreting enrichment or recall.")
    report={"status":"completed","release":"1.0","source_commit":PIN,"runtime":versions,"settings":config,
            "matched_pairs":matches,"inputs":inputs,"tables":tables}
    # Retain the ordinary source outputs, including intermediately produced statistical tables.
    products=ROOT/"original"
    products.mkdir()
    (work/"results").rename(products/"results")
    for name in ("config.json","methods.tsv","predictions.tsv"):
        shutil.copyfile(work/name,products/name)
    (ROOT/"original-summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    if warnings:
        (ROOT/"source-warnings.txt").write_text("\n".join(warnings)+"\n",encoding="utf-8")


if __name__=="__main__":
    try:
        run(json.loads(Path(sys.argv[1]).read_bytes()))
    except (Unavailable,ValueError,OverflowError,KeyError,OSError,subprocess.SubprocessError) as exc:
        (ROOT/"source-error.txt").write_text(str(exc)+"\n",encoding="utf-8")
        print(str(exc),file=sys.stderr,flush=True)
        sys.exit(3 if isinstance(exc,Unavailable) else 2)
