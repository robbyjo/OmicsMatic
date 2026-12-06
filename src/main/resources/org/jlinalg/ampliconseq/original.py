"""Invoke the pinned CRUK Cambridge Institute ampliconseq scientific workflow and R stage."""
import csv
import errno
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

class Missing(Exception):
    pass

def require_file(value):
    path=Path(value).absolute()
    if not path.is_file():raise Missing("Supply the required file "+str(path))
    return path

def executable(value):
    path=shutil.which(str(value))
    if not path:raise Missing("Install the executable or supply its full path: "+str(value))
    return require_file(path)

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(2**20),b""):h.update(block)
    return h.hexdigest()

def write(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8")

def run(args,work,env):
    print("Running:",str(args[0]),flush=True)
    subprocess.run([str(x) for x in args],cwd=work,env=env,check=True)

def source_files(root,release):
    result={}
    for name,expected in release["source_files"].items():
        path=require_file(root/name)
        if digest(path)!=expected:raise ValueError("Upstream source differs from release 1.0 at "+name)
        result[path]=expected
    return result

def table(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        sep="," if path.suffix.lower()==".csv" else "\t"
        reader=csv.DictReader(f,delimiter=sep,skipinitialspace=True)
        return list(reader.fieldnames or []),list(reader)

def table_size(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        rows=csv.reader(f,delimiter="\t");header=next(rows,None)
        if not header or len(header)<2:raise ValueError("Missing tabular header in "+path.name)
        return sum(1 for _ in rows)

def require_products(directory,names):
    for name in names:
        p=directory/name
        if not p.is_file() or p.stat().st_size==0:raise ValueError("Original workflow omitted required output "+name)

def promote(published,products,work):
    for path in sorted(published.rglob("*")):
        if path.is_symlink() and (not path.exists() or not path.resolve().is_relative_to(work)):
            raise ValueError("Invalid published output link: "+str(path.relative_to(published)))
        if path.is_dir():continue
        if not path.is_file():raise ValueError("Unrecognized published output "+path.name)
        dest=products/path.relative_to(published);dest.parent.mkdir(parents=True,exist_ok=True)
        if dest.exists():raise ValueError("Output collision "+str(dest))
        shutil.copyfile(path,dest)

INTS={"maxDistanceFromAmpliconEnd","maximumReadsPerAlignmentStart","minimumMappingQualityForPileup","minimumBaseQualityForPileup","minimumDepthForBackgroundNoise","minimumNumberForFittingBackgroundNoise","chunkSizeForFittingBackgroundNoise","readChunkSizeForFittingBackgroundNoise","sequenceContextLength","minimumDepthForHighConfidenceCalls","minimumAltDepthForHighConfidenceCalls","jvmOverhead"}
FLOATS={"excludeHighestFractionForBackgroundNoise","maximumAlleleFractionForBackgroundNoise"}
BOOLS={"requireBothEndsAnchored","vepAnnotation","vepPickOneAnnotationPerVariant"}
PATHS={"specificVariants","blacklistedVariants","vepCacheDir"}
TEXT={"vepSpecies","vepAssembly"}

def settings_file(value):
    path=require_file(value)
    if path.suffix.lower()==".json":
        vals=json.loads(path.read_text())
        if not isinstance(vals,dict):raise ValueError("Settings JSON must contain one object")
    else:
        vals={}
        with path.open(newline="",encoding="utf-8-sig") as f:
            for row in csv.reader(f,delimiter="\t"):
                if len(row)!=2 or not row[0] or row[0] in vals:raise ValueError("Use unique upstream setting names and tab-separated values")
                vals[row[0]]=row[1]
    settings={}
    for k,v in vals.items():
        if k in INTS:settings[k]=int(v)
        elif k in FLOATS:settings[k]=float(v)
        elif k in BOOLS:
            if str(v).lower() not in {"true","false"}:raise ValueError("Expected true/false for "+k)
            settings[k]=str(v).lower()=="true"
        elif k in PATHS:settings[k]=str((path.parent/str(v)).absolute())
        elif k in TEXT:settings[k]=str(v)
        else:raise ValueError("Unsupported release setting "+k)
    return settings

def bam_index(bam):
    for name in dict.fromkeys((bam,bam.resolve())):
        candidates=[]
        if name.suffix==".bam":
            candidates.extend((name.with_suffix(".bai"),name.with_suffix(".csi")))
        candidates.extend((Path(str(name)+".bai"),Path(str(name)+".csi")))
        for candidate in candidates:
            if candidate.is_file():return candidate
    raise Missing("The original ExtractAmpliconRegions requires an indexed coordinate-sorted BAM. Run samtools index on "+str(bam)+" or restore the matching adjacent BAI or CSI.")

def stage_regular(source,target,expected):
    try:
        os.link(source.resolve(),target)
    except OSError as exc:
        if exc.errno not in {errno.EXDEV,errno.EACCES,errno.EPERM,errno.EMLINK,errno.EOPNOTSUPP}:raise
        shutil.copyfile(source,target)
        if digest(target)!=expected:raise ValueError("Staged input copy differs: "+str(source))

def samples(opt,work,hashes):
    sheet=require_file(opt["samples"]);cols,rows=table(sheet)
    if not {"ID","Sample"}<=set(cols) or not rows:raise ValueError("Sample sheet requires ID and Sample, with at least one record")
    directory=Path(opt.get("bam-dir",sheet.parent)).absolute()
    alias=work/"alignments";alias.mkdir()
    normalized=work/"samples.tsv"
    with normalized.open("x",encoding="utf-8",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n");writer.writerow(["ID","Sample","BAM"])
        observed=set();prefixes=set()
        for i,row in enumerate(rows,1):
            row={k:(v.strip() if v is not None else "") for k,v in row.items()}
            label=row["ID"]
            if not label or label=="NA":raise ValueError("Original sample sheet contains a missing library ID")
            if not re.fullmatch(r"[\w][ \w.+=,@-]*",label):raise ValueError("Library ID cannot safely form an upstream output filename")
            prefix=label.replace(" ","_",1)
            if label in observed or prefix in prefixes:raise ValueError("Duplicate library ID or output prefix")
            observed.add(label);prefixes.add(prefix)
            if not row["Sample"] or row["Sample"]=="NA":raise ValueError("Supply a sample for every library")
            if "BAM" in cols and row["BAM"] in {"","NA"}:raise ValueError("Supply a BAM for every library")
            bam=require_file(directory/(row["BAM"] if "BAM" in cols else label+".bam"))
            index=bam_index(bam)
            staged=alias/f"library-{i}.bam"
            for src,dest in ((bam,staged),(index,staged.with_suffix(index.suffix))):
                hashes[src]=digest(src)
                stage_regular(src,dest,hashes[src])
            writer.writerow([label,row["Sample"],str(staged)])
    return normalized,len(rows)

def workflow(opt,source,spec,work,published,env,hashes,stage):
    engine=executable(opt.get("nextflow","nextflow"))
    version=subprocess.run([str(engine),"-version"],env=env,cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    m=re.search(r"version\s+(\d+)\.(\d+)\.(\d+)",version.stdout)
    if version.returncode or not m or tuple(map(int,m.groups()))<(25,10,0):raise Missing("Install Nextflow 25.10.0 or newer and a compatible JVM")
    ref=require_file(opt["reference"]);panel=require_file(opt["amplicons"]);sheet=require_file(opt["samples"])
    for p in [engine,ref,require_file(str(ref)+".fai"),require_file(ref.with_suffix(".dict")),panel,sheet]:
        hashes[p]=digest(p)
    normalized,n=samples(opt,work,hashes)
    params={}
    if "settings" in opt:
        f=require_file(opt["settings"]);hashes[f]=digest(f);params=settings_file(f)
    for k in ("specificVariants","blacklistedVariants"):
        if k in params:
            p=require_file(params[k]);hashes[p]=digest(p)
    if params.get("vepAnnotation"):
        cache=Path(params.get("vepCacheDir","/reference_data/vep_cache"))/params.get("vepSpecies","homo_sapiens")/("115_"+params.get("vepAssembly","GRCh37"))
        if not cache.is_dir():raise Missing("Restore the Ensembl VEP 115 cache directory "+str(cache))
    params.update(samples=str(normalized),bamDir=None,amplicons=str(panel),referenceGenomeFasta=str(ref),variantCaller=opt.get("variant-caller","VarDict"),minimumAlleleFraction=float(opt.get("min-af",.01)),outputDir=str(published))
    args=[engine,"-log",stage/"nextflow.log","run",source/"ampliconseq.nf","-params-file",work/"params.json","-work-dir",work/"tasks","-with-trace",stage/"trace.tsv"]
    write(work/"params.json",params)
    backend=opt.get("backend","local")
    if backend=="userspace":
        if not opt.get("runtime-dir"):raise Missing("Pass --runtime-dir for the verified linux/amd64 CRUK-CI image")
        rt=Path(opt["runtime-dir"]);launcher=executable(rt/"bin/exec");manifest=require_file(rt/"OCI.json")
        if json.loads(manifest.read_text()).get("manifest_sha256")!=spec["oci_manifest_sha256"]:raise ValueError("Unexpected CRUK-CI OCI image")
        hashes[launcher]=digest(launcher);hashes[manifest]=digest(manifest)
        env["AMPLICONSEQ_SOURCE_BIN"]=str(source/"bin")
        config=work/"backend.config"
        quoted=str(launcher).replace("\\","\\\\").replace("'","\\'")
        config.write_text("process.shell = ['"+quoted+"', '/bin/bash', '-ue']\n")
        args.extend(["-c",config])
    elif backend in {"docker","singularity"}:
        executable(backend)
        args.extend(["-with-"+backend,spec["container"].split(":")[0]+"@sha256:"+spec["oci_manifest_sha256"]])
    elif backend=="local":
        for exe in ("Rscript","gatk","extract-amplicon-regions","pileup-counts","add-assorted-annotations-to-vcf","annotate-vcf-with-amplicon-ids"):executable(exe)
        if params["variantCaller"].lower()=="vardict":executable("vardict-java")
    else:raise ValueError("Unknown workflow backend "+backend)
    run(args,work,env)
    trace=stage/"trace.tsv"
    if not trace.is_file():raise ValueError("Nextflow did not emit its task trace")
    with trace.open(newline="") as f:tasks=list(csv.DictReader(f,delimiter="\t"))
    if not tasks or any(x.get("status") not in {"COMPLETED","CACHED"} or x.get("exit") not in {"0","-"} for x in tasks):raise ValueError("Nextflow trace contains a missing or unsuccessful task")
    require_products(published,["ampliconseq_qc_report.html","alignment_coverage_metrics.csv","amplicon_coverage_metrics.csv","variants.txt","variants.csv","pileup_counts.txt","position_noise_thresholds.txt","library_noise_thresholds.txt"])
    if len(list((published/"vcf").glob("*.vcf")))!=n:raise ValueError("Expected a published VCF for each library")
    warnings=[]
    if not params.get("vepAnnotation",False):warnings.append("VEP annotation was disabled for this run. Supply a matching Ensembl VEP cache and enable vepAnnotation to obtain consequence annotations.")
    if not table_size(published/"variants.txt"):warnings.append("The original caller produced a header-only variant summary. Check the panel, input depth and caller settings.")
    return {"nextflow_version":".".join(m.groups()),"backend":backend,"libraries":n,"tasks":len(tasks),"completed":sum(x["status"]=="COMPLETED" for x in tasks),"variant_rows":table_size(published/"variants.txt"),"pileup_rows":table_size(published/"pileup_counts.txt"),"warnings":warnings}

def fit(opt,source,work,published,env,hashes):
    exe=executable(opt.get("rscript","Rscript"));hashes[exe]=digest(exe)
    query=subprocess.run([str(exe),"--vanilla","-e","stopifnot(all(vapply(c('optparse','tidyverse','fitdistrplus'),requireNamespace,logical(1),quietly=TRUE)))"],env=env,cwd=work)
    if query.returncode:raise Missing("Supply Rscript with optparse, tidyverse and fitdistrplus")
    args=[exe,"--vanilla",source/"bin/compute_background_noise_thresholds.R"]
    for k in ("pileup-counts","variants"):
        if k in opt:
            f=require_file(opt[k]);hashes[f]=digest(f);args+=["--"+k,f]
    for k in ("minimum-depth","exclude-highest-fraction","maximum-allele-fraction","minimum-number-for-fitting","chunk-size","read-chunk-size"):
        if k in opt:args+=["--"+k,str(opt[k])]
    for k in ("position","library"):args+=["--"+k+"-thresholds",published/(k+"-thresholds.tsv")]
    run(args,work,env)
    require_products(published,["position-thresholds.tsv","library-thresholds.tsv"])
    output={"warnings":[]}
    for kind in ("position","library"):
        f=published/(kind+"-thresholds.tsv")
        with f.open(encoding="utf-8",newline="") as h:
            reader=csv.DictReader(h,delimiter="\t");count=finite=0
            for row in reader:
                count+=1
                if row["Allele fraction threshold"] not in {"NA","NaN",""}:finite+=1
        output[kind+"_rows"]=count;output[kind+"_defined_thresholds"]=finite
        if finite==0:output["warnings"].append("The original R model returned no estimable "+kind+" thresholds. Check read depth, replicate counts and the fitting exclusions.")
    return output

def main(job):
    operation=job["operation"];opt=job["options"];stage=Path(job["stage"]).resolve();products=Path(job["products"]).resolve()
    try:
        spec=json.loads(require_file(job["release"]).read_text());source=Path(opt["source"]).resolve()
        hashes=source_files(source,spec)
        with tempfile.TemporaryDirectory(prefix="ampliconseq-",dir=job["scratch"]) as temp:
            work=Path(temp);published=work/"publish";published.mkdir()
            env=os.environ.copy()
            env.update(NXF_ANSI_LOG="false",NXF_DISABLE_CHECK_LATEST="true",NXF_HOME=str(work/"nxf-home"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
            if operation=="fit-noise-original": result=fit(opt,source,work,published,env,hashes)
            elif operation=="run-original":result=workflow(opt,source,spec,work,published,env,hashes,stage)
            else:raise ValueError("Unknown AmpliconSeq operation")
            for p,h in hashes.items():
                if not p.is_file() or digest(p)!=h:raise ValueError("A source or input changed during analysis: "+str(p))
            products.mkdir(parents=True,exist_ok=True);promote(published,products,work)
            write(stage/"input-sha256.json",{str(p):h for p,h in hashes.items()})
            result.update(status="PASS",release=spec["release"],commit=spec["commit"],operation=operation,files_verified=len(hashes))
            write(stage/"original-result.json",result)
    except (Missing,FileNotFoundError) as exc:
        (stage/"runtime-error.txt").write_text(str(exc)+"\n");print(exc,file=sys.stderr);return 3
    except Exception as exc:
        (stage/"runtime-error.txt").write_text(str(exc)+"\n");print(exc,file=sys.stderr);return 2
    return 0

if __name__=="__main__":
    raise SystemExit(main(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))))
