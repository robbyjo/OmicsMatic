"""Prepare the published 23-person Armenian GRCh37 array using the released IBIS mapper."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request
import zipfile

work = Path(sys.argv[1]).resolve()
out = work / "observed"
out.mkdir(exist_ok=True)
refs = work / "refs"
checks = {"bed": "a6d80aa6eb450e11290e5c861de6b354", "bim": "7ba34e506f1b8468a1b99fd8100f58e3", "fam": "b32be4e22853c4d2821f18fbd5c3d255"}
published_ids = {"bed": 49921797, "bim": 49921800, "fam": 49921794}
for ext, digest in checks.items():
    if not (refs/f"armenians.{ext}").exists():
        urllib.request.urlretrieve(f"https://ndownloader.figshare.com/files/{published_ids[ext]}",refs/f"armenians.{ext}")
    assert hashlib.md5((refs / f"armenians.{ext}").read_bytes()).hexdigest() == digest
# Three independent GRCh37 positions. The published array has unplaced and non-autosomal records.
positions = {row[1]: (row[0], row[3]) for row in (line.split() for line in (refs / "armenians.bim").open()) if row[1] in ("rs7412", "rs7903146", "rs1801133")}
assert positions == {"rs7412": ("19","45412079"), "rs7903146": ("10","114758349"), "rs1801133": ("1","11856378")}
subprocess.run(["plink2","--bfile",str(refs/"armenians"),"--autosome","--make-bed","--out",str(out/"autosomes")],check=True)
maps = []
with zipfile.ZipFile(refs/"map-archive.zip") as archive:
    for chrom in range(1,23):
        mapped = out / f"map{chrom}.tsv"
        maps.append(str(mapped))
        with archive.open(f"plink.chr{chrom}.GRCh37.map") as src, mapped.open("w") as dest:
            dest.write("chromosome position rate map_cM\n")
            for rec in src:
                c, _, cm, bp = rec.decode().split()
                dest.write(f"{c}\t{bp}\t0\t{cm}\n")
with (out/"cohort.bim").open("w") as bim, (out/"add-map.log").open("w") as log:
    subprocess.run(["perl",str(Path.home()/".local/opt/omicsmatic/ibis/1.20.9/bin/add-map-plink.pl"),"--cm",str(out/"autosomes.bim"),*maps],stdout=bim,stderr=log,check=True)
for ext in ("bed","fam"):
    shutil.copyfile(out/f"autosomes.{ext}",out/f"cohort.{ext}")
rows = [line.split() for line in (out/"cohort.bim").open()]
report = {"source_doi":"10.6084/m9.figshare.27277578.v1","assembly":"GRCh37","samples":len((out/"cohort.fam").read_text().splitlines()),"bim_markers":len(rows),"positive_bp_markers":sum(int(r[3])>0 for r in rows),"chromosomes":len(set(r[0] for r in rows)),"coordinate_sentinels":positions}
(out/"panel.json").write_text(json.dumps(report,indent=2)+"\n")
print(report)