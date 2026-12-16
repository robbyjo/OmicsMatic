"""Restore the eight original P013 coordinate inputs and verify their Git object identities."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha1, sha256
import json
from pathlib import Path
import re
import urllib.parse
import urllib.request

REVISION = "aeae5e96a14879395d69f8cc87053a2cba62c823"
SOURCE = "https://git.ecdf.ed.ac.uk/api/v4/projects/soufi_lab%2Fmotif_mononucleosome/repository/"
CHROM = "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/mm9.chrom.sizes"
PANEL = "MEFMNase_merged_nuc_dyad_positions.bed"
BASE = ("motifs_on_nucs.R","motifs_on_nucs.bash","README.md")


def get(url,filename,expected_size=None):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"OmicsMatic research reference validation"}),timeout=60) as r:
        with filename.open("xb") as f:
            while chunk:=r.read(1024*1024):
                f.write(chunk)
    if expected_size is not None and filename.stat().st_size!=expected_size:
        raise ValueError("Unexpected source size for "+str(filename))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    folder=a.out
    folder.mkdir(parents=True,exist_ok=False)
    tree=folder/"repository-tree.json"
    get(SOURCE+"tree?"+urllib.parse.urlencode({"ref":REVISION,"recursive":"true","per_page":100}),tree)
    entries={f["path"]:f for f in json.loads(tree.read_text())}
    def recover(name):
        uri=SOURCE+"files/"+urllib.parse.quote(name,safe="")+"/raw?ref="+REVISION
        file=folder/name
        get(uri,file)
        size=file.stat().st_size
        git=sha1(f"blob {size}\0".encode())
        digest=sha256()
        with file.open("rb") as inp:
            while piece:=inp.read(1024*1024):
                git.update(piece)
                digest.update(piece)
        if git.hexdigest()!=entries[name]["id"]:
            raise ValueError((name,git.hexdigest(),entries[name]["id"]))
        return name,{"url":uri,"git_blob":git.hexdigest(),"sha256":digest.hexdigest(),"bytes":size}
    key,meta=recover("motifs_on_nucs.R")
    sources={key:meta}
    jobs=[]
    for i,line in enumerate((folder/key).read_text().splitlines(),1):
        if line.startswith(("plot_heatmap(","plot_motif(")):
            n=re.search(r'"[.]/([^"]+)"',line).group(1)
            if line.startswith("plot_heatmap(") and re.search(r',\s*500,\s*"',line):ext=500
            elif line.startswith("plot_motif(") and re.search(r'ext\s*=\s*200',line):ext=200
            else:raise ValueError((i,line))
            jobs.append({"file":n,"line":i,"flank":ext,"vector":re.search("My_Chrom_Sizes_[0-9]",line).group()})
    if len(jobs)!=8 or len(set(r["file"]for r in jobs))!=8:raise ValueError(jobs)
    with ThreadPoolExecutor(max_workers=4) as pool:
        sources.update(pool.map(recover,[BASE[1],BASE[2],*[r["file"] for r in jobs],PANEL]))
    get(CHROM,folder/"mm9.chrom.sizes")
    f=folder/"mm9.chrom.sizes"
    sources[f.name]={"url":CHROM,"sha256":sha256(f.read_bytes()).hexdigest(),"bytes":f.stat().st_size}
    (folder/"sources.json").write_text(json.dumps({"revision":REVISION,"sources":sources,"jobs":jobs},indent=2)+"\n")


if __name__=="__main__":
    main()
