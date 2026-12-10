"""Enumerate the public GEO series, raw-member manifest and both authors' repository trees."""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path
from urllib.parse import urlsplit
import requests

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201852/suppl/"
SOFT = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201852&targ=self&form=text&view=full"
REPOS = [(13460,"d92ddfe98a2a8c8b1adf55956ef4d4d85349614b"),(13456,"aeae5e96a14879395d69f8cc87053a2cba62c823")]
BASE = "https://git.ecdf.ed.ac.uk/api/v4/projects/"


def get(url, **params):
    r=requests.get(url,params=params,timeout=60)
    r.raise_for_status()
    return r


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    geo=get(SOFT).text
    names=sorted({line.split(" = ",1)[1].strip().rsplit("/",1)[-1] for line in geo.splitlines()
                  if line.startswith("!Series_supplementary_file = ")})
    raw=get(GEO+"filelist.txt").text
    raw_names=[fields[1] for line in raw.splitlines() if (fields:=line.split("\t"))[0]=="File"]
    if len(raw_names)!=12 or not any(name.endswith(".mcool") for name in names):
        raise RuntimeError("Inspect GEO series response and complete raw file manifest")
    repos=[]
    for project,ref in REPOS:
        prefix=BASE+str(project)
        records=[];page=1
        while page:
            response=get(prefix+"/repository/tree",ref=ref,recursive="true",per_page=100,page=page)
            records.extend(response.json()); page=int(response.headers.get("X-Next-Page") or 0)
        paths=sorted(entry["path"] for entry in records)
        repos.append({"project":project,"url":get(prefix).json()["web_url"],"commit":ref,"all_entries":len(paths),
                      "sorted_path_list_sha256":hashlib.sha256(("\n".join(paths)+"\n").encode()).hexdigest(),
                      "named_loop_or_fithichip_paths":[n for n in paths if "loop" in n.lower() or "fithichip" in n.lower()],
                      "broadpeak_paths":[n for n in paths if n.lower().endswith(".broadpeak")]})
    maps={}
    for sample in ["MEF","mESC"]:
        data=json.loads((args.panel/sample/"map.json").read_text())
        for key in ["http_range_sha256"]:
            data["source_http_ranges_hashed"]=len(data.pop(key))
        maps[sample]=data
    report={"study":"P013","geo_series":"GSE201852","geo_SOFT":SOFT,"geo_raw_manifest":GEO+"filelist.txt",
            "series_supplementary_files":len(names),"series_file_counts_by_suffix":dict(Counter(Path(n).suffix for n in names)),
            "all_series_contact_maps":[n for n in names if n.endswith(".mcool")],
            "series_named_loop_or_bedpe_files":[n for n in names if "loop" in n.lower() or ".bedpe" in n.lower()],
            "raw_tar_members":raw_names,"original_repositories":repos,"source_maps":maps,
            "original_peak_annotations":json.loads((args.panel/"peaks"/"peaks.json").read_text()),
            "limitations":"The examined series and repositories supply original Micro-C and early ChIP peak data. The authors' per-foreground BEDPE calls, final-state peak assignments, exact FitHiChIP revision, and Figure 4c track scores have not been identified there. This is a file/name inventory of public releases, not proof about unpublished inputs."}
    args.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
