"""Build measured yeast transcript alignments from deposited raw reads and the authors' confident read lengths."""
import collections,gzip,hashlib,json,re,subprocess,sys,urllib.request
from pathlib import Path
ROOTURL="https://ftp.ensembl.org/pub/release-113/"
URLS={
 "genome.fa.gz":ROOTURL+"fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz",
 "annotation.gtf.gz":ROOTURL+"gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.113.gtf.gz",
 "GSM346111_fp_rich1_chr_best.txt.gz":"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM346nnn/GSM346111/suppl/GSM346111_fp_rich1_chr_best.txt.gz",
 "SRR014374.fastq.gz":"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR014/SRR014374/SRR014374.fastq.gz"}
def h(p,mode="sha256"):
 with p.open("rb") as f:return hashlib.file_digest(f,mode).hexdigest()
def make(r):
 p=r/"inputs";ref=r/"yeast-refs";work=r/"yeast-build"
 for dest in [p,ref,work,p/"yeast-bam"]:dest.mkdir(exist_ok=True)
 inputs={}
 for name,url in URLS.items():
  f=(p if name.startswith("SRR") else ref)/name
  if not f.exists():urllib.request.urlretrieve(url,f)
  inputs[name]={"url":url,"bytes":f.stat().st_size,"sha256":h(f)}
  if name.startswith("SRR"):assert h(f,"md5")=="fb97028293a91e399888d5ca77596bfe"
 chrom={};seq=[]
 with gzip.open(ref/"genome.fa.gz","rt") as f:
  for ln in f:
   if ln.startswith(">"):
    if seq:chrom[c]="".join(seq).upper()
    c=ln[1:].split()[0];seq=[]
   else:seq.append(ln.strip())
 if seq:chrom[c]="".join(seq).upper()
 features=collections.defaultdict(lambda:collections.defaultdict(list))
 with gzip.open(ref/"annotation.gtf.gz","rt") as f:
  for ln in f:
   if ln.startswith("#"):continue
   c,_,typ,l,hg,_,strand,_,meta=ln.rstrip().split("\t")
   if typ not in {"exon","CDS","start_codon","stop_codon"}:continue
   tr=re.search(r'transcript_id "([^"]+)"',meta)
   if tr:features[(tr[1],c,strand)][typ].append((int(l),int(hg)))
 flank=60;cdna=work/"transcripts.fa";anno=p/"yeast-annotation.tsv";gtf=p/"yeast-transcripts.gtf"
 with cdna.open("w") as seqout,anno.open("w") as ann,gtf.open("w") as g:
  print("transcript","l_tr","l_utr5","l_cds","l_utr3",sep="\t",file=ann)
  for (tx,c,strand),x in sorted(features.items()):
   if len(x["exon"])!=1 or len(x["CDS"])!=1 or len(x["stop_codon"])!=1 or len(x["start_codon"])!=1:continue
   l=min(i for i,j in x["CDS"]+x["stop_codon"]);end=max(j for i,j in x["CDS"]+x["stop_codon"])
   if l<=flank or end+flank>len(chrom[c]) or (end-l+1)%3!=0:continue
   sequence=chrom[c][l-1-flank:end+flank]
   if strand=="-":sequence=sequence.translate(str.maketrans("ACGT","TGCA"))[::-1]
   print(">"+tx,sequence,sep="\n",file=seqout);print(tx,len(sequence),flank,end-l+1,flank,sep="\t",file=ann)
   # A GTF in the *original chromosomal coordinates* for independently testing native upstream annotation construction.
   meta='gene_id "'+tx+'"; transcript_id "'+tx+'";'
   for typ,lo,hi in [("exon",l-flank,end+flank),("CDS",l,end)]:
    print(c,"OmicsMatic",typ,lo,hi,".",strand,"0" if typ=="CDS" else ".",meta,sep="\t",file=g)
 lengths={};ambiguous=set()
 with gzip.open(ref/"GSM346111_fp_rich1_chr_best.txt.gz","rt") as f:
  for line in f:
   v=line.strip().split("\t")
   if len(v)!=8 or line.startswith("#") or not v[6].isdigit():continue
   key=v[0];n=int(v[6])
   if int(v[7]) or not 23<=n<=33 or (key in lengths and lengths[key]!=n):ambiguous.add(key)
   else:lengths[key]=n
 for key in ambiguous:lengths.pop(key,None)
 fasta=work/"observed-reads.fa";seen=passed=0
 with gzip.open(p/"SRR014374.fastq.gz","rt") as fq,fasta.open("w") as out:
  while seen<1000000:
   h1=fq.readline()
   if not h1:break
   s=fq.readline().strip();fq.readline();fq.readline();seen+=1
   n=lengths.get(s)
   if n:print(">"+h1[1:].split()[0],s[:n],sep="\n",file=out);passed+=1
 assert passed>10000,(passed,seen)
 idx=work/"genes";subprocess.run(["bowtie-build","-q",cdna,idx],check=True)
 with (work/"bowtie.log").open("w") as log,(work/"alignments.sam").open("w") as out:
  subprocess.run(["bowtie","-S","-f","-v","1","-m","1","--best","--strata","--norc","-p","2",idx,fasta],stderr=log,stdout=out,check=True)
 bam=p/"yeast-bam/SRR014374.bam"
 subprocess.run(["samtools","view","-b","-F","4","-o",bam,work/"alignments.sam"],check=True)
 count=int(subprocess.check_output(["samtools","view","-c",bam],text=True));assert count>10000
 (p/"yeast-bams.tsv").write_text("sample\tbam\nSRR014374\tyeast-bam/SRR014374.bam\n")
 (r/"yeast-provenance.json").write_text(json.dumps(dict(source="GSM346111 / GSE13750, Footprints-rich-1, S288c-related cultured budding yeast",sources=inputs,
  read_prefix=seen,matched_unambiguous_published_width=passed,uniquely_mapped=count,constructed_flank=flank,
  transcript_selection="Single-exon nuclear or mitochondrial complete coding transcripts, release 113. CDS includes the annotated stop codon. Both flanks are fixed genomic sequence windows, not measured isoform boundaries.",
  alignment="Bowtie 1, max one mismatch, unique only, sense transcript alignments, mapped 23–33 nt reads with unambiguous original projected width."),indent=2)+"\n")
if __name__=="__main__":make(Path(sys.argv[1]).resolve())
