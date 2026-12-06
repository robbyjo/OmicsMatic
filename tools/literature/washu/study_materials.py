"""Retrieve the public source tracks for P089 and P126, with closed HTTP range checks."""
import argparse
import concurrent.futures as cf
import hashlib
import json
import os
from pathlib import Path
import re
import time

import requests


def get(url, headers=None):
    for attempt in range(6):
        try:
            response = requests.get(url, headers=headers, timeout=(15, 100))
            response.raise_for_status()
            return response
        except requests.RequestException:
            if attempt == 5:
                raise
            time.sleep(2 ** attempt)


def checked_file(url, path, size=None, md5=None):
    if path.exists():
        if size is not None and path.stat().st_size != size:
            raise ValueError(path)
    else:
        temporary = path.with_suffix(path.suffix + ".part")
        if size is None or size < 16 * 1024 ** 2:
            temporary.write_bytes(get(url).content)
        else:
            chunk = 16 * 1024 ** 2
            with temporary.open("wb") as handle:
                handle.truncate(size)
            with temporary.open("r+b", buffering=0) as handle:
                def part(start):
                    end = min(start + chunk, size) - 1
                    response = get(url, {"Range": f"bytes={start}-{end}"})
                    if response.status_code != 206 or response.headers["Content-Range"] != f"bytes {start}-{end}/{size}" or len(response.content) != end - start + 1:
                        raise ValueError((url, start, end, response.headers))
                    assert os.pwrite(handle.fileno(), response.content, start) == len(response.content)
                with cf.ThreadPoolExecutor(8) as pool:
                    list(pool.map(part, range(0, size, chunk)))
        if size is not None and temporary.stat().st_size != size:
            raise ValueError((path, "length"))
        if md5:
            with temporary.open("rb") as source:
                if hashlib.file_digest(source, "md5").hexdigest() != md5:
                    raise ValueError((path, "md5"))
        temporary.replace(path)
    with path.open("rb") as source:
        sha = hashlib.file_digest(source, "sha256").hexdigest()
    return dict(name=path.name, source_url=url, bytes=path.stat().st_size, sha256=sha)


def roadmap(index):
    block = index.split("var data_imp_chr_12m_hg38 =", 1)[1].split("];", 1)[0].split("var ", 1)[0]
    base = re.search(r'"url_head":"([^"]+)"', block)[1]
    entries = re.findall(r'"eid":"(E\d{3})"[^\n]+?"url_tail":"([^"]+)"', block)
    if len(entries) != 127 or len(set(x[0] for x in entries)) != 127:
        raise ValueError("Expected 127 independent epigenomes")
    return [(eid, base + name) for eid, name in entries]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("part", choices=["roadmap","4dn","geo","comparative","cortex","metadata","P046","H1","H1-archive"])
    args=parser.parse_args()
    directory=args.directory
    directory.mkdir(exist_ok=True, parents=True)
    if args.part == "roadmap":
        url="https://egg2.wustl.edu/roadmap/web_portal/"
        rows=[checked_file(url + "data.js", directory/"data.js"), checked_file(url + "imputed.html", directory/"roadmap.html")]
        entries=roadmap((directory/"data.js").read_text())
        def track(entry):
            _, src=entry
            return [checked_file(u, directory/u.rsplit("/",1)[-1]) for u in (src,src+".tbi")]
        with cf.ThreadPoolExecutor(8) as pool:
            for pair in pool.map(track, entries):
                rows.extend(pair)
    elif args.part == "4dn":
        rows=[]
        for name in ["4DNFI1UEG1HD","4DNFIVK5JOFU"]:
            accession=json.loads((directory/(name+".json")).read_text())
            u=accession["open_data_url"]
            rows.append(checked_file(u,directory/u.rsplit("/",1)[-1],accession["file_size"],accession["md5sum"]))
    elif args.part=="H1":
        public={"P003.pdf":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12804090.1/PMC12804090.1.pdf",
                "P003-supplement.pdf":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12804090.1/41586_2025_9890_MOESM1_ESM.pdf",
                "zenodo-17467184.json":"https://zenodo.org/api/records/17467184",
                "zenodo-17485344.json":"https://zenodo.org/api/records/17485344"}
        for accession in ["4DNFI22FB8HD","4DNFITDBR2LR","4DNFIOUDCJRH","4DNFI82R42AD","4DNFIEEF14ST"]:
            public[accession+".json"]=f"https://data.4dnucleome.org/{accession}/?format=json"
        rows=[checked_file(u,directory/f) for f,u in public.items()]
        for accession in ["4DNFI22FB8HD","4DNFIOUDCJRH"]:
            f=json.loads((directory/(accession+".json")).read_text())
            u=f["open_data_url"]
            rows.append(checked_file(u,directory/u.rsplit("/",1)[-1],f["file_size"],f["md5sum"]))
        for item in json.loads((directory/"zenodo-17467184.json").read_text())["files"]:
            if item["key"] in {"SPIN.tar.gz","README.md","reptiming.zip"}:
                rows.append(checked_file(item["links"]["self"],directory/("P003-"+item["key"]),item["size"],item["checksum"].split(":")[1]))
    elif args.part=="H1-archive":
        item=next(row for row in json.loads((directory/"zenodo-17467184.json").read_text())["files"] if row["key"]=="input_data.tar.gz")
        rows=[checked_file(item["links"]["self"], directory/"P003-input_data.tar.gz", item["size"], item["checksum"].split(":")[1])]
    elif args.part=="metadata":
        public={"P046-session.json":"https://shen-ijones.s3.us-west-1.amazonaws.com/NH_Final_Brower/eg-session-w0V39y_qR-fedd6750-1956-11f0-b3b4-fffa1c45cca7.json",
                "P053-hub.html":"https://epigenome.wustl.edu/BrainComparativeEpigenome/",
                "P053-hub.js":"https://epigenome.wustl.edu/BrainComparativeEpigenome/static/js/main.e525b898.js",
                "hg38.chrom.sizes":"https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes",
                "WatchDHL-tree.json":"https://api.github.com/repos/ForceField17/WatchDHL/git/trees/0c2acf16705d189007f140e2b210c2b900994892?recursive=1"}
        for n,id in [("P089","PMC10703697"),("P126","PMC11549050"),("P053","PMC10719095")]:
            public[n+".pdf"]=f"https://pmc-oa-opendata.s3.amazonaws.com/{id}.1/{id}.1.pdf"
        for n in ["GSE63525","GSE80820"]:
            public[n+".soft"]=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={n}&targ=self&form=text&view=full"
        for n in ["4DNES3JX38V5","4DNFI1UEG1HD","4DNFIXP4QG5B","4DNFIVK5JOFU"]:
            public[n+".json"]=f"https://data.4dnucleome.org/{n}/?format=json"
        rows=[checked_file(url,directory/file) for file,url in public.items()]
    elif args.part=="P046":
        session=json.loads((directory/"P046-session.json").read_text())
        rows=[]
        for track in session["tracks"]:
            if track["type"]=="longrange":
                for u in (track["url"],track["url"]+".tbi"):
                    rows.append(checked_file(u,directory/u.rsplit("/",1)[-1]))
    elif args.part=="cortex":
        rows=[]
        for species,size in [("human",1436726560),("macaque",1307051593)]:
            url=f"https://epigenome.wustl.edu/renlab/{species}_m1_atac/L2_3_IT_ATAC_RPKM.bw"
            rows.append(checked_file(url,directory/(species+"-L2_3_IT_ATAC_RPKM.bw"),size))
    elif args.part=="comparative":
        rows=[]
        for species, size in [("rheMac10",1472047425),("calJac4",1468378657),("mm10",766296117)]:
            name=f"hg38_{species}_axt.gz"
            url="https://vizhub.wustl.edu/public/hg38/weaver/"+name
            rows.extend([checked_file(url,directory/name,size),
                         checked_file(url+".tbi",directory/(name+".tbi"))])
    else:
        names=[("GSE80820","GSE80820_HiChIP_GM_cohesin.hic",1259345289),
               ("GSE63525","GSE63525_GM12878_insitu_DpnII_combined.hic",7336983317)]
        rows=[]
        for geo,name,size in names:
            u=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo[:-3]}nnn/{geo}/suppl/{name}"
            rows.append(checked_file(u,directory/name,size))
    (directory.parent/("source-"+args.part+".json")).write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    main()
