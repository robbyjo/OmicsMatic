"""Compare all native READv2 numeric and categorical outputs with the pinned Python release."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
import re
from pathlib import Path
import shutil
import subprocess
import tarfile

ORIG = Path("/tmp/omicsmatic-readv2-original-20261208")
DEFAULT_STAGE = Path("/tmp/omicsmatic-readv2-native-20261208")
REFERENCE = Path.home()/".local/share/omicsmatic/ibdseq/review-v1"
RESULTS = ("Read_Results.tsv", "meansP0_AncientDNA_normalized_READv2")
ANCIENT = {
    "median-genome": [],
    "mean-windows": ["--norm-method","mean","--window-size","10000000","--window-est"],
    "max-2pow": ["--norm-method","max","--window-size","50000000","--2pow"],
    "external": ["--norm-method","value","--norm-value","0.25"],
}
DIPLOID = {
    "diploid-jackknife": ["--window-size","10000","--2pow"],
    "diploid-window-mean": ["--norm-method","mean","--window-est","--window-size","10000"],
    "diploid-default": [],
}
def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def save(path, data):
    with path.open("x") as out:
        json.dump(data,out,indent=2,allow_nan=False)
        out.write("\n")

def prepare(root):
    root.mkdir(exist_ok=True)
    panel = root/"panel"
    panel.mkdir()
    tar = REFERENCE/"measured-22-trio-comparison.tar.gz"
    expected = "c10d74c972487e71a7842766aea414350bb39c722c23a5ce80604ac08d149030"
    assert sha(tar) == expected
    index = json.loads((REFERENCE/"inventory.json").read_bytes())["member_sha256"]
    member = "panel/measured.vcf.gz"
    vcf = panel/"measured.vcf.gz"
    with tarfile.open(tar) as archive, archive.extractfile(member) as src, vcf.open("xb") as out:
        shutil.copyfileobj(src,out)
    assert sha(vcf) == index[member]
    proc = subprocess.run(["plink2","--vcf",str(vcf),"--double-id","--vcf-half-call","missing",
                           "--max-alleles","2","--snps-only","just-acgt","--make-bed","--out",str(panel/"measured")],
                          check=True,capture_output=True,text=True)
    (panel/"conversion.txt").write_text(proc.stdout+proc.stderr)
    fam = (panel/"measured.fam").read_text().splitlines()
    bim = (panel/"measured.bim").read_text().splitlines()
    assert len(fam) == 66 and len(bim) > 1000
    save(panel/"source.json",dict(source_archive_sha256=expected,input_vcf_sha256=sha(vcf),people=len(fam),markers=len(bim),
         plink=subprocess.check_output(["plink2","--version"],text=True).strip(),
         plink_input_sha256={ext:sha(panel/("measured."+ext)) for ext in ("bed","fam","bim")}))
    for name, opts in DIPLOID.items():
        folder=root/"original"/name
        folder.mkdir(parents=True)
        for ext in ("bed","fam","bim"):
            (folder/("cohort."+ext)).symlink_to(panel/("measured."+ext))
        translate={"--window-size":"--window_size","--window-est":"--window_est","--norm-method":"--norm_method"}
        args=[translate.get(opt,opt) for opt in opts]
        with (folder/"caller.log").open("w") as log:
            subprocess.run([str(ORIG/"runtime/venv/bin/python"),str(ORIG/"READ2.py"),"-i","cohort",*args],
                           cwd=folder,stdout=log,stderr=subprocess.STDOUT,check=True)
        for ext in ("bed","fam","bim"):
            (folder/("cohort."+ext)).unlink()

def table(path):
    with path.open() as file:
        rows = csv.DictReader(file,delimiter="\t")
        data = {r["PairIndividuals"]:r for r in rows}
        return rows.fieldnames,data

def check_num(expected, observed, field, diff):
    a,b=float(expected),float(observed)
    if not math.isfinite(a) or not math.isfinite(b):
        assert a==b or (math.isnan(a) and math.isnan(b)), (field,expected,observed)
    else:
        assert math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-12),(field,expected,observed)
        diff[field]=max(diff.get(field,0),abs(a-b))

def compare(root, jar):
    profiles = {}
    for name,opts in {**ANCIENT,**DIPLOID}.items():
        empirical = name in ANCIENT
        src = ORIG/"direct"/name if empirical else root/"original"/name
        prefix = ORIG/"reference/Srubnaya.subset_bed" if empirical else root/"panel/measured"
        out = root/"native"/name
        out.parent.mkdir(exist_ok=True)
        subprocess.run(["java","-Xmx2g","-Djava.awt.headless=true","-jar",str(jar),"readv2","kinship","--bfile",
                        str(prefix),"--out",str(out),*opts,"--no-config"],check=True)
        diff,classes={},Counter()
        fields_checked = 0
        for t in RESULTS:
            columns,expected=table(src/t)
            names,got=table(out/t)
            assert columns==names and list(expected)==list(got) and len(got)==(91 if empirical else 2145)
            for pair in expected:
                for col in columns:
                    a,b=expected[pair][col],got[pair][col]
                    if col in ("PairIndividuals","Rel","1st_Type") or a=="NA":
                        assert a==b,(name,col,a,b)
                    elif col.startswith("KinshipCoefficient_95"):
                        x=a.split(",");y=b.split(",")
                        assert len(x)==len(y)==2
                        for aa,bb in zip(x,y): check_num(aa,bb,col,diff)
                    else: check_num(a,b,col,diff)
                    fields_checked += 1
                if t==RESULTS[0]:classes[got[pair]["Rel"]]+=1
        assert (out/"READ.pdf").is_file()==(src/"READ.pdf").is_file()==empirical
        if empirical:assert (out/"READ.pdf").read_bytes().startswith(b"%PDF-")
        normalizer=float(re.search(r"^normalization_value: (.+)$",(out/"manifest.yaml").read_text(),flags=re.M).group(1))
        profiles[name]=dict(genotype_panel="Srubnaya" if empirical else "22 measured diploid trios",pairs=len(expected),
             fields_checked=fields_checked,max_absolute_differences=diff,relationships=dict(classes),
             native_sha256={t:sha(out/t) for t in RESULTS},upstream_sha256={t:sha(src/t) for t in RESULTS},
             normalizer=normalizer,generated_plot=empirical)
    save(root/"comparison.json",dict(status="PASS",source="READ2.py release 2.1.1",jar_sha256=sha(jar),profiles=profiles,
         prespecified_numeric_tolerance=dict(relative=1e-10,absolute=1e-12),diploid_panel=json.loads((root/"panel/source.json").read_bytes())))

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["prepare","compare"])
    parser.add_argument("--root",type=Path,default=DEFAULT_STAGE)
    parser.add_argument("--jar",type=Path)
    a=parser.parse_args()
    (prepare(a.root) if a.action=="prepare" else compare(a.root,a.jar))
