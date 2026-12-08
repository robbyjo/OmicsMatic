"""Check runtime dependencies, coordinate errors and known v2.0 silent zero-length retention."""
import csv,gzip,json,subprocess,sys
from pathlib import Path
from original_runtime import PREFIX,sha,save
from original_qualify import cmd
def main(r,jar):
 inputs=r/"inputs";c=r/"control-inputs";c.mkdir(exist_ok=True)
 with gzip.open(inputs/"mouse-reads.tsv.gz","rt") as f:
  reader=csv.DictReader(f,delimiter="\t");header=reader.fieldnames;rr=list(reader)
 rows=[]
 for i,x in enumerate(rr):
  x=x.copy();x["sample"]="retained" if x["length"]=="27" else "no_27";rows.append(x)
 def write(name,rs):
  p=c/name
  with p.open("w") as f:
   w=csv.DictWriter(f,fieldnames=header,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(rs)
  return p
 partial=write("partial.tsv",rows)
 unknown=write("unknown.tsv",[dict(rows[0],transcript="absent_in_reference")])
 wrong=write("coordinate.tsv",[dict(rows[0],end3=rows[0]["end5"])])
 manifest=c/"missing-bam.tsv";manifest.write_text("sample\tbam\nS1\tabsent.bam\n")
 d=r/("diagnostic-"+sha(jar)[:12]);d.mkdir(exist_ok=True)
 base={"reads":inputs/"mouse-reads.tsv.gz","annotation":inputs/"mouse-annotation.tsv"}
 cases=[("missing-reads",3,{"reads":c/"absent"},"--reads"),("missing-runtime",3,{"rscript":c/"no-R"},"--rscript"),
  ("missing-package-library",3,{"r-library":c/"absent-lib"},"--r-library"),
  ("missing-bam",3,{"bams":manifest},"relative paths"),("unusable-coordinates",2,{"reads":wrong},"end3 - end5"),
  ("unknown-transcripts",2,{"reads":unknown},"absent from the annotation"),
  ("empty-filter-one-sample",2,{"reads":partial,"length-filter":"custom","min-length":27,"max-length":27},"zero retained"),
  ("no-admitted-length",2,{"length-filter":"custom","min-length":900,"max-length":999},"zero footprints"),
  ("no-anchor",2,{"reads":write("no-anchor.tsv",[dict(x,end5=1,end3=x["length"]) for x in rows[:100] if int(x["cds_start"])>70])},"anchor")]
 out=[]
 for name,expected,delta,diagnosis in cases:
  dest=d/name;o=base.copy()
  if "bams" in delta:del o["reads"]
  o.update(delta);o["out"]=dest
  if not dest.exists():
   x=subprocess.run(cmd(jar,o),capture_output=True,text=True);assert x.returncode==expected,(name,x.returncode,x.stderr[-350:])
  assert json.loads((dest/"analysis-status.json").read_text())["exit_code"]==expected
  assert diagnosis.lower() in (dest/"WARNINGS.md").read_text().lower() and not (dest/"sites.tsv").exists(),name
  out.append(dict(case=name,exit_code=expected,diagnosis=diagnosis))
 script='a<-commandArgs(TRUE);.libPaths(c(a[1],.libPaths()));library(data.table);setDTthreads(1);x<-fread(a[2]);y<-split(x,by="sample",keep.by=FALSE);z<-riboWaltz::length_filter(y,length_filter_mode="custom",length_range=27L,txt=TRUE,txt_file=a[3]);n<-fread(a[3]);stopifnot(n[sample=="no_27",final_reads]==0L,nrow(z[["no_27"]])==nrow(y[["no_27"]]),nrow(z[["no_27"]])>0L)'
 subprocess.run(["Rscript","--vanilla","-e",script,PREFIX,partial,c/"upstream-zero.tsv"],check=True,capture_output=True)
 save(r/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=sha(jar),cases=out,upstream_zero_filter_returned_unfiltered_rows=True))
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
