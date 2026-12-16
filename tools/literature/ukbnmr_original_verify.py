from pathlib import Path
import argparse,csv,gzip,hashlib,json,os,shutil,subprocess
from concurrent.futures import ThreadPoolExecutor

def run(args, output):
    with output.open("wb") as dest:
        return subprocess.run(args,stdout=dest,stderr=subprocess.STDOUT,
                         env={**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","R_DATATABLE_NUM_THREADS":"1"}).returncode

def compare(p, jar, r, prefix="run-"):
    def tables(path):
        with path.open(encoding="utf-8",newline="") as f:
            return list(csv.DictReader(f,delimiter="\t"))
    def one(case):
        name,file,algorithm,remove,skip=case
        ref=p/(prefix+"stock-"+name); normal=p/(prefix+"normal-"+name)
        source=p/file
        direct_source=p/"release.tsv" if file.endswith(".gz") else source
        rc=run([r,"--vanilla",p/"direct.R",direct_source,algorithm,remove,skip,ref],p/(prefix+"ref-"+name+".log"))
        if rc:raise RuntimeError((name,"direct",rc,(p/(prefix+"ref-"+name+".log")).read_text()[-350:]))
        rc=run(["java","-Xmx1g","-jar",jar,"ukbnmr","correct-original","--input",source,"--out",normal,
                "--algorithm",algorithm,"--remove-outlier-plates",remove,"--skip-biomarker-qc-flags",skip,"--rscript",r,"--no-config","--no-log"],p/(prefix+"pkg-"+name+".log"))
        if rc:raise RuntimeError((name,"packaged",rc,(p/(prefix+"pkg-"+name+".log")).read_text()[-800:]))
        expected=(ref/"actual-algorithm.txt").read_text().strip()
        with (normal/"runtime.tsv").open() as f: rt=dict(csv.reader(f,delimiter="\t"))
        assert rt["algorithm_used"]==expected
        inventory=tables(normal/"tables.tsv")
        assert set(a.name for a in ref.glob("*.tsv"))==set(a["table"]+".tsv" for a in inventory)
        max_error=0.0
        table_byte_matches=0
        differing_numeric_values=0
        for a in inventory:
            path=normal/(a["table"]+".tsv")
            if path.read_bytes()==(ref/path.name).read_bytes(): table_byte_matches+=1
            else:
                aas=tables(ref/path.name); bbs=tables(path)
                assert len(aas)==len(bbs) and aas[0].keys()==bbs[0].keys()
                for aa,bb in zip(aas,bbs):
                    for col,val in aa.items():
                        if val!=bb[col]:
                            assert col not in ("eid","visit_index","Processing.Batch","Shipment.Plate")
                            delta=abs(float(val)-float(bb[col]))
                            assert delta<=1e-12*max(1.0,abs(float(val))), (name,path.name,col)
                            differing_numeric_values+=1
                            max_error=max(max_error,delta)
            if name=="default":
                original=tables(p/"memory-stock"/path.name)
                returned=tables(path)
                assert len(original)==len(returned)
                for orig,got in zip(original,returned):
                    assert orig.keys()==got.keys()
                    for col,src in orig.items():
                        val=got[col]
                        if src==val: continue
                        if len(src)==20 and src.endswith("Z") and src[:10]+" "+src[11:19]==val: continue
                        assert abs(float(src)-float(val))<=1e-12*max(1.0,abs(float(src))), (path.name,col)
        status=json.loads((normal/"analysis-status.json").read_text())
        info=dict(case=name,algorithm_requested=int(algorithm),algorithm_used=int(expected),status=status["status"],
                  tables={a["table"]:[int(a["rows"]),int(a["columns"])] for a in inventory},all_table_bytes_equal=table_byte_matches==len(inventory),different_numeric_cells=differing_numeric_values,maximum_absolute_difference=max_error)
        if name=="calibration":
            truth={a["Shipment.Plate"]:a["Processing.Batch"] for a in tables(p/"plate-truth.tsv")}
            actual=tables(normal/"sample_processing.tsv")
            assert all(truth[a["Shipment.Plate"]]==a["Processing.Batch"] for a in actual)
            assert len(set(a["Shipment.Plate"] for a in actual))==len(truth)==3189
            info.update(real_plate_mappings=len(truth),empirical_batches=len(set(truth.values())),
                        checked_control_rows=len(actual),concentrations_and_other_covariates="controlled design using sampled package test values")
        print(name,info,flush=True)
        return info
    cases=[("default","release.tsv","2","true","false"),("early-algorithm","release.tsv","1","true","false"),
           ("keep-outliers-and-skip-flags","release.tsv.gz","2","false","true"),
           ("batch-fallback","fallback.tsv","2","true","false"),("calibration","plate-registry.tsv","2","false","true")]
    with ThreadPoolExecutor(2) as pool:result=list(pool.map(one,cases))
    return result

def diagnostics(p, jar, r, incompatible_library=None):
    (p/"invalid.tsv").write_text("eid\tfeature\n1\t1.23\n",encoding="utf-8")
    (p/"no-processing.tsv").write_text("eid\t23464-0.0\t23764-0.0\n1\t0.11\tNA\n",encoding="utf-8")
    cases=[("missing-runtime",p/"release.tsv",p/"absent-Rscript",[],3),
           ("missing-input",p/"missing.tsv",r,[],3),
           ("unrecognized-fields",p/"invalid.tsv",r,[],2),
           ("missing-processing",p/"no-processing.tsv",r,[],2),
           ("missing-library",p/"release.tsv",r,["--r-library",str(p/"absent-library")],3)]
    if incompatible_library:
        cases.append(("incompatible-data-table",p/"release.tsv",Path("/usr/bin/Rscript"),
                      ["--r-library",str(incompatible_library)],3))
    result=[]
    for case,source,exe,extra,expected in cases:
        dest=p/("diagnostic-"+case)
        code=run(["java","-jar",jar,"ukbnmr","correct-original","--input",source,"--rscript",exe,"--out",dest,
                *extra,"--no-log","--no-config"],p/(case+".log"))
        status=json.loads((dest/"analysis-status.json").read_text())
        assert code==expected==status["exit_code"] and not(dest/"biomarkers.tsv").exists(),(case,code,status)
        result.append(dict(case=case,exit_code=code,status=status["status"],no_scientific_product=True))
    return result

PREPARE=r'''args <- commandArgs(TRUE)
root <- args[[1]]
suppressPackageStartupMessages(library(ukbnmr))
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
x <- copy(test_data)
fwrite(x, file.path(root,"release.tsv"), sep="\t", na="NA", dateTimeAs="write.csv")
# Actual plate-to-batch mapping; the other columns explicitly describe a controlled design.
key <- getFromNamespace("plate_batch_map","ukbnmr")
stopifnot(nrow(key)==3189L, !anyDuplicated(key$Shipment.Plate))
n <- nrow(key)
i <- rep(seq_len(n),each=8)
j <- rep(0:7,n)
set.seed(1703)
design <- data.table(eid=seq_along(i))
design[["23649-0.0"]] <- key$Shipment.Plate[i]
design[["23650-0.0"]] <- 1L+(i%%3L)
design[["23660-0.0"]] <- paste0(LETTERS[1L+j%%4L],sprintf("%02d",1L+(j+(i%%5L))%%8L))
start <- as.POSIXct("2015-01-01",tz="UTC") + 86400*floor((i-1L)/4) + j*1810
design[["23659-0.0"]] <- format(start,"%Y-%m-%d %H:%M:%S",tz="UTC")
design[["23658-0.0"]] <- format(start+600+sample(100:3000,length(i),replace=TRUE),"%Y-%m-%d %H:%M:%S",tz="UTC")
for (field in c("23464","23465","23466")) {
 vals <- na.omit(x[[paste0(field,"-0.0")]])
 design[[paste0(field,"-0.0")]] <- sample(vals,length(i),replace=TRUE)
}
fwrite(design,file.path(root,"plate-registry.tsv"),sep="\t",na="NA")
fallback <- copy(x)
drop <- grep("^20282-",names(fallback),value=TRUE)
fallback[, (drop) := NULL]
fallback[1, "23649-0.0" := "9999999999999"]
fwrite(fallback,file.path(root,"fallback.tsv"),sep="\t",na="NA",dateTimeAs="write.csv")
fwrite(key,file.path(root,"plate-truth.tsv"),sep="\t")
'''
DIRECT=r'''suppressPackageStartupMessages(library(ukbnmr))
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
p <- commandArgs(TRUE)
d <- if(p[[1]]=="stock-in-memory") ukbnmr::test_data else fread(file=p[[1]],sep="\t",na.strings=c("","NA"),keepLeadingZeros=TRUE)
ans <- ukbnmr::remove_technical_variation(d, version=as.integer(p[[2]]),remove.outlier.plates=(p[[3]]=="true"),skip.biomarker.qc.flags=(p[[4]]=="true"))
dir.create(p[[5]])
for (item in names(ans)) {
 if (item=="algorithm_version") writeLines(as.character(ans[[item]]),file.path(p[[5]],"actual-algorithm.txt")) else fwrite(ans[[item]], file.path(p[[5]],paste0(item,".tsv")),sep="\t",na="NA")
}
'''

if __name__=="__main__":
    parser=argparse.ArgumentParser(description="Compare ukbnmr 2.2 correction with the ordinary OmicsMatic CLI.")
    for field in ("jar","rscript","work","report"):
        parser.add_argument("--"+field,type=Path,required=True)
    parser.add_argument("--incompatible-library",type=Path)
    opt=parser.parse_args()
    p=opt.work.resolve()
    p.mkdir(exist_ok=False,parents=True)
    r=opt.rscript.resolve()
    jar=opt.jar.resolve()
    (p/"prepare.R").write_text(PREPARE)
    (p/"direct.R").write_text(DIRECT)
    subprocess.run([r,"--vanilla",p/"prepare.R",p],check=True)
    subprocess.run([r,"--vanilla",p/"direct.R","stock-in-memory","2","true","false",p/"memory-stock"],check=True)
    with (p/"release.tsv").open("rb") as f,gzip.open(p/"release.tsv.gz","wb") as g:shutil.copyfileobj(f,g)
    output=dict(jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
                public_input="ukbnmr 2.2 independently sampled test_data and the empirical 3,189-plate/19-batch key",
                cases=compare(p,jar,r),diagnostics=diagnostics(p,jar,r,opt.incompatible_library))
    opt.report.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8")
