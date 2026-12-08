"""Restore the two MIT/Artistic-2.0 upstream sources and verify the actual imported R functions."""
import hashlib,json,os,subprocess,sys,tarfile,urllib.request
from pathlib import Path
PREFIX=Path.home()/".local/opt/omicsmatic/ribowaltz/2.0/R-library"
PINS=[("GenomicFeatures","1.54.4","Bioconductor/GenomicFeatures","0d0ab32d823bbe236ddd2a970fae6bf202583026","fbff3ebc06f3460cadea98dad167f482187b36b08d889fe62ccf80a2ea507bfb","runtime-deps/GenomicFeatures-R318.tar.gz"),
      ("riboWaltz","2.0","LabTranslationalArchitectomics/riboWaltz","d28b561c97b5fb24a123fc06cd52f9a9b87920e4","a652a6f3f1652588405f15eb2be0c454526e0dfc3888050e36a895de61d92ea1","riboWaltz-v2.0.tar.gz")]
def sha(p):
 with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2)+"\n")
def main(r):
 os.umask(0o077);r.mkdir(mode=0o700,exist_ok=True,parents=True);PREFIX.mkdir(mode=0o700,exist_ok=True,parents=True)
 env=dict(os.environ,R_LIBS_USER=str(PREFIX),OPENBLAS_NUM_THREADS="1")
 def R(code):return subprocess.check_output(["Rscript","--vanilla","-e",code],env=env,text=True)
 entries=[]
 for pkg,version,repo,pin,h,name in PINS:
  url="https://codeload.github.com/"+repo+"/tar.gz/"+pin;p=r/name;p.parent.mkdir(exist_ok=True)
  if not p.exists():urllib.request.urlretrieve(url,p)
  assert sha(p)==h
  with tarfile.open(p) as t:
   d=next(m for m in t if m.name.count("/")==1 and m.name.endswith("/DESCRIPTION"))
   s=t.extractfile(d).read().decode();lic=next(x.split(": ",1)[1] for x in s.splitlines() if x.startswith("License: "))
   assert "Version: "+version+"\n" in s
  run=R('cat(tryCatch(as.character(packageVersion("'+pkg+'",lib.loc=Sys.getenv("R_LIBS_USER"))),error=function(e)"missing"))')
  if run!=version:subprocess.run(["R","CMD","INSTALL","--no-docs","--no-multiarch","-l",PREFIX,p],env=env,check=True)
  entries.append(dict(package=pkg,version=version,commit=pin,source=url,license=lic,sha256=h,bytes=p.stat().st_size))
 code='loadNamespace("riboWaltz");loadNamespace("GenomicFeatures");stopifnot(is.function(GenomicFeatures::makeTxDbFromGFF),is.function(riboWaltz::bamtolist),is.function(riboWaltz::psite),is.function(riboWaltz::frame_psite_length));x<-sort(loadedNamespaces());cat(paste(x,vapply(x,function(z)as.character(packageVersion(z)),character(1)),sep="\\t"),sep="\\n")'
 versions=dict(x.split("\t") for x in R(code).splitlines() if "\t" in x)
 save(r/"ORIGINAL-RUNTIME.json",dict(status="PASS",version="2.0",sources=entries,r_version=R("cat(R.version.string)"),
      loaded_namespace_versions=versions,installed="$HOME/.local/opt/omicsmatic/ribowaltz/2.0/R-library",
      alignment_tools={n:subprocess.check_output(c,text=True,errors="replace").splitlines()[0] for n,c in [("bowtie",["bowtie","--version"]),("samtools",["samtools","--version"])]}))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
