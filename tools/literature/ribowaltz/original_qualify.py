"""Compare every scientific field and source R object through the final packaged CLI."""
import collections,concurrent.futures,csv,gzip,hashlib,json,subprocess,sys
from pathlib import Path
from original_runtime import sha,save
NAMES=["mouse-auto","mouse-periodic","mouse-custom-3end","mouse-5end","mouse-bam","mouse-split","yeast-auto","yeast-stop","yeast-periodic","yeast-gtf"]
TABLES=["offsets.tsv","sites.tsv","frames.tsv","region-frames.tsv","best-offset.tsv"]
def cmd(jar,opts):
 return ["java","-jar",jar,"ribowaltz","original",*[val for k,v in opts.items() for val in ("--"+k,str(v))]]
def options(root,name):
 p=root/"inputs";yeast=name.startswith("yeast")
 o={"annotation":p/("yeast-annotation.tsv" if yeast else "mouse-annotation.tsv")}
 if yeast or name=="mouse-bam":o["bams"]=p/("yeast-bams.tsv" if yeast else "mouse-bams.tsv")
 else:o["reads"]=p/("mouse-split.tsv.gz" if name=="mouse-split" else "mouse-reads.tsv.gz")
 if name.endswith("gtf"):del o["annotation"];o["gtf"]=p/"yeast-transcripts.gtf"
 if "periodic" in name:o.update({"length-filter":"periodicity","periodicity-threshold":50})
 if "custom" in name:o.update({"length-filter":"custom","min-length":27,"max-length":30})
 if name.endswith("5end"):o["extremity"]="5end"
 if name.endswith("3end"):o["extremity"]="3end"
 if name.endswith("stop"):o["start"]="false"
 return o
def run_one(r,jar,stage,name):
 direct=r/"direct"/name;d=stage/name;o=options(r,name);o["out"]=d
 if not d.exists():
  with (stage/(name+".log")).open("w") as log:subprocess.run(cmd(jar,o),stdout=log,stderr=subprocess.STDOUT,check=True)
 assert json.loads((d/"analysis-status.json").read_text())["exit_code"]==0
 tables={}
 for k in TABLES:
  x,y=direct/k,d/k
  assert sha(x)==sha(y),(name,k)
  with x.open() as f:
   normal=csv.reader(f,delimiter="\t");header=next(normal);rows=sum(1 for _ in normal)
  tables[k]={"rows":rows,"columns":len(header),"all_fields_byte_identical":True}
 check='a<-commandArgs(TRUE);x<-readRDS(a[1]);y<-readRDS(a[2]);stopifnot(identical(names(x),names(y)));print(vapply(names(x),function(k)isTRUE(all.equal(x[[k]],y[[k]],check.attributes=FALSE)),logical(1)));stopifnot(all(vapply(names(x),function(k)isTRUE(all.equal(x[[k]],y[[k]],check.attributes=FALSE)),logical(1))));cat(identical(x,y))'
 rv=subprocess.check_output(["Rscript","--vanilla","-e",check,direct/"original.rds",d/"original.rds"],text=True)
 with (d/"runtime.tsv").open() as f:stats=list(csv.DictReader(f,delimiter="\t"))
 return dict(profile=name,tables=tables,source_r_objects_equal_by_value=True,source_r_object_identical=rv.strip().endswith("TRUE"),
             samples=len(stats),imported=sum(int(row["imported"]) for row in stats),filtered=sum(int(row["filtered"]) for row in stats),sites=sum(int(row["sites"]) for row in stats))
def main(r,jar):
 tag=sha(jar);stage=r/("packaged-"+tag[:12]);stage.mkdir(exist_ok=True)
 with concurrent.futures.ThreadPoolExecutor(3) as p:runs=list(p.map(lambda n:run_one(r,jar,stage,n),NAMES))
 def bylen(p):
  with p.open() as f:return {int(d["length"]):d for d in csv.DictReader(f,delimiter="\t")}
 frozen=bylen(r/"inputs/deposited-offsets.tsv");fresh=bylen(r/"direct/mouse-auto/offsets.tsv");common=sorted(frozen.keys() & fresh.keys())
 diff={k:sum(frozen[v][k]!=fresh[v][k] for v in common) for k in fresh[common[0]]}
 save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=tag,profiles=runs,source="v2.0",
     equivalent_tables=sum(len(p["tables"]) for p in runs),total_assigned_rows_compared=sum(p["sites"] for p in runs),
     total_table_fields=sum(t["rows"]*t["columns"] for p in runs for t in p["tables"].values()),
     stored_mouse_offsets=dict(deposited=len(frozen),recomputed=len(fresh),common=len(common),differing_fields_by_column=diff,
       extra_deposited_lengths=sorted(frozen.keys()-fresh.keys()),extra_recomputed_lengths=sorted(fresh.keys()-frozen.keys())),
     yeast=json.loads((r/"yeast-provenance.json").read_text())))
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
