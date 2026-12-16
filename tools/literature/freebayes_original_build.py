"""Build unmodified FreeBayes v1.3.2 from pinned upstream tag and Git submodule tarballs."""
import argparse,configparser,hashlib,io,json,os,subprocess,tarfile
from pathlib import Path
from urllib.request import Request,urlopen

REPO="freebayes/freebayes"
TAG="54bf40915ae7e46798503471ac57f593efdb5493"
COMPONENTS={"": {"SeqLib","vcflib","intervaltree"}, "SeqLib":{"bwa","fermi-lite","htslib"},
            "vcflib":{"tabixpp","smithwaterman","multichoose","fastahack","intervaltree","filevercmp"},
            "vcflib/tabixpp":{"htslib"}}

def fetch(url):
    with urlopen(Request(url,headers={"User-Agent":"OmicsMatic-source-qualification"}),timeout=120) as response:
        return response.read()

def unpack(data,dest):
    dest.mkdir(parents=True,exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        for mem in tar:
            parts=Path(mem.name).parts[1:]
            if not parts:continue
            relative=Path(*parts)
            if relative.is_absolute() or ".." in relative.parts:raise ValueError("Unexpected source archive member")
            tar.extract(mem.replace(name=relative.as_posix()),dest,filter="data")

def prepare(root,repo,commit,key,records):
    target=root/key
    url=f"https://codeload.github.com/{repo}/tar.gz/{commit}"
    data=fetch(url)
    if not key and hashlib.sha256(data).hexdigest()!="a58c77fb4ae5cc32c1bc5b1c2038b46307954ebb69fdd77e8b590bacb7488c76":
        raise ValueError("Unexpected tagged source archive")
    unpack(data,target)
    records.append({"path":key or ".","repository":repo,"commit":commit,"archive_sha256":hashlib.sha256(data).hexdigest()})
    needed=COMPONENTS.get(key,set())
    if not needed:return
    tree=json.loads(fetch(f"https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1"))
    pins={x["path"]:x["sha"] for x in tree["tree"] if x["type"]=="commit"}
    cfg=configparser.ConfigParser()
    cfg.read(target/".gitmodules")
    for section in cfg.sections():
        child=cfg[section]["path"]
        if child in needed:
            project=cfg[section]["url"].removeprefix("https://github.com/").removesuffix(".git")
            prepare(root,project,pins[child],(Path(key)/child).as_posix(),records)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--build",type=Path,required=True,help="New private stage")
    ap.add_argument("--jobs",type=int,default=3)
    args=ap.parse_args()
    stage=args.build.resolve();stage.mkdir(parents=True,exist_ok=False)
    workspace=stage/"sources";records=[]
    prepare(workspace,REPO,TAG,"",records)
    (stage/"source-components.json").write_text(json.dumps(records,indent=2)+"\n")
    # GitHub's tag tarball has no .git directory. Feed its independently resolved tag to
    # the original Makefile's supported release-version input, outside the source tree.
    version=stage/"source-tag.txt";version.write_text("v1.3.2\n")
    jobs=max(1,args.jobs)
    cflags="-O2 -g0 -fcommon -D_FILE_OFFSET_BITS=64"
    cxxflags="-O2 -g0 -std=gnu++14 -D_FILE_OFFSET_BITS=64"
    make=["make","CFLAGS="+cflags,"CXXFLAGS="+cxxflags,"CC=gcc -fcommon","C=gcc -fcommon"]
    environment={**os.environ,"CFLAGS":cflags,"CXXFLAGS":cxxflags,"CC":"gcc -fcommon"}
    def run(cmd,cwd):
        subprocess.run(cmd,cwd=cwd,check=True,env=environment)
    # Finish dependent static libraries in order before the parallel top-level compile.
    run(make+["RELEASED_VERSION_FILE="+str(version),"autoversion"],workspace/"src")
    run(["./configure"],workspace/"SeqLib")
    run(make+[f"-j{jobs}"],workspace/"SeqLib")
    # The original target copies tabix.hpp for compilation units that do not declare the dependency.
    run(make+["../vcflib/tabixpp/tabix.o"],workspace/"src")
    run(make+["../vcflib/smithwaterman/SmithWatermanGotoh.o"],workspace/"src")
    run(make+[f"-j{jobs}","../bin/freebayes"],workspace/"src")
    result=workspace/"bin/freebayes"
    reported=subprocess.check_output([result,"--version"],text=True).strip()
    if not reported.endswith("v1.3.2"):raise ValueError(reported)
    print("FreeBayes",result,hashlib.file_digest(result.open("rb"),"sha256").hexdigest(),reported)
if __name__=="__main__":
    main()
