"""Serialize the released mouse footprint coordinates as a BAM to test the genuine bamtolist interface."""
import csv,gzip,subprocess,sys
from pathlib import Path
def main(r):
 d=r/"inputs";out=d/"mouse-bam";out.mkdir(exist_ok=True)
 with gzip.open(d/"mouse-reads.tsv.gz","rt") as f:reads=list(csv.DictReader(f,delimiter="\t"))
 with (d/"mouse-annotation.tsv").open() as f:lengths={x["transcript"]:int(x["l_tr"]) for x in csv.DictReader(f,delimiter="\t")}
 for x in reads:lengths[x["transcript"]]=max(lengths.get(x["transcript"],0),int(x["end3"]))
 assert {x["sample"] for x in reads}=={"Samp1"}
 sam=r/"mouse-read-coordinates.sam"
 with sam.open("w") as f:
  print("@HD\tVN:1.6\tSO:unsorted",file=f)
  for tx,l in lengths.items():print("@SQ","SN:"+tx,"LN:"+str(l),sep="\t",file=f)
  for i,x in enumerate(reads):print("r"+str(i),0,x["transcript"],x["end5"],255,x["length"]+"M","*",0,0,"*","*",sep="\t",file=f)
 subprocess.run(["samtools","view","-b","-o",out/"Samp1.bam",sam],check=True)
 (d/"mouse-bams.tsv").write_text("sample\tbam\nSamp1\tmouse-bam/Samp1.bam\n")
 for x,s in zip(reads,("odd","even")*(len(reads)//2+1)):x["sample"]=s
 with gzip.open(d/"mouse-split.tsv.gz","wt") as f:
  w=csv.DictWriter(f,fieldnames=list(reads[0]),delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(reads)
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
