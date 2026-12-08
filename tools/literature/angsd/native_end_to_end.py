"""Check the ordinary two-command Java workflow from a human chromosome-X BAM to four estimates."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path,decoded=False):
    opener=gzip.open if decoded else open
    with opener(path,"rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","bam","direct-counts","hapmap","expected","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    args=["java","-Xmx2g","-jar",a.jar,"angsd"]
    for name,options in [("counts",["--bam",a.bam,"--region","X:20000001-21000000","--min-mapq","30","--min-baseq","30",
                                    "--revision","0.935","--out",a.out/"counts"]),
                         ("estimate",["--counts",a.out/"counts/counts.icnts.gz","--hapmap",a.hapmap,
                                      "--start","20000000","--end","21000000","--threads","2","--seed","7","--max-jackknife","100",
                                      "--write-counts","true","--out",a.out/"estimate"])]:
        with (a.out/(name+".log")).open("xb") as log:subprocess.run([*args,name,*options],stdout=log,stderr=subprocess.STDOUT,check=True)
    assert digest(a.out/"counts/counts.icnts.gz",True)==digest(a.direct_counts,True)
    files=["sites.tsv","results.tsv","selected-counts.tsv"]
    assert all(digest(a.out/"estimate"/f)==digest(a.expected/f) for f in files)
    with (a.out/"comparison.json").open("x") as f:
        json.dump({"status":"PASS","package_sha256":digest(a.jar),"decompressed_counts_equal":True,
                   "all_site_and_estimator_tables_equal":True,"matched_tables":files},f,indent=2);f.write("\n")
    print("Native BAM to estimate workflow passed")


if __name__=="__main__":
    main()
