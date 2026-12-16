"""Check printed axis labels and raster shapes in the author's eight archived study plots."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha1,sha256
import json
from pathlib import Path
import re
import urllib.parse
import urllib.request

from iranges_p013_sources import REVISION,SOURCE


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--authors",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    meta=json.loads((a.authors/"sources.json").read_text())
    entries={v["path"]:v["id"] for v in json.loads((a.authors/"repository-tree.json").read_text())}
    src=(a.authors/"motifs_on_nucs.R").read_text().splitlines()
    def inspect(j):
        name=re.search(r'"[.]/([^"]+)"',src[j["line"]-2]).group(1)
        url=SOURCE+"files/"+urllib.parse.quote(name,safe="")+"/raw?ref="+REVISION
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"OmicsMatic coordinate study verification"}),timeout=60) as r:
            source_id=r.headers.get("X-Gitlab-Blob-Id")
            if source_id!=entries[name]:raise ValueError((name,source_id))
            size=int(r.headers["Content-Length"])
            data=r.read(min(size,262144))
        info={"line":j["line"],"file":name,"source_url":url,"original_file_bytes":size,"git_blob":source_id}
        if j["flank"]==500:
            found=re.search(rb"/ImageType 1 def\s+/Width (\d+) def\s+/Height (\d+) def",data)
            if found is None:raise ValueError(name)
            end=data.index(b"\nimage\n",found.end())+len(b"\nimage\n")
            retained=data[:end]
            info.update({"raster_width":int(found.group(1)),"raster_height":int(found.group(2)),
                         "scope":"through first image operator, excludes underlying raster"})
        else:
            if len(data)!=size or sha1(f"blob {size}\0".encode()+data).hexdigest()!=source_id:raise ValueError(name)
            retained=data
            labels=sorted(set(re.findall(rb"\((-?[0-9]+)\) +[0-9.-]+ [0-9.-]+ +t[a-z]*",data)))
            if not labels:
                labels=sorted(set(re.findall(rb"\((-?[0-9]+)\)",data)))
            info.update({"printed_integer_labels":[int(i) for i in labels],"scope":"complete original small PostScript"})
        target=a.out/("line"+str(j["line"])+(".psheader" if j["flank"]==500 else ".ps"))
        target.write_bytes(retained)
        return {**info,"retained_file":target.name,"retained_bytes":len(retained),"retained_sha256":sha256(retained).hexdigest()}
    with ThreadPoolExecutor(max_workers=4)as pool:
        results=list(pool.map(inspect,meta["jobs"]))
    (a.out/"plot-metadata.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    main()
