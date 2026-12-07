"""Check scientific source comparisons and preserve genuine human-locus posterior results, including source failures."""
import argparse
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
import tarfile
import requests

def shabytes(b):return hashlib.sha256(b).hexdigest()
def filemap(p):
    rows=[l.split() for l in (p/"model_post").read_text().splitlines()]
    return {r[0]:tuple(map(float,r[1:])) for r in rows if r[0]!="SNP_ID"}
def main(root,retained):
    data=json.loads((root/"ORIGINAL-DIRECT.json").read_text());rows=data["results"];idx={(r["release"],r["name"]):r for r in rows}
    for r in rows:
        if r["status"]=="reportable" and r["histogram_enabled"]:
            if abs(sum(i*x for i,x in enumerate(r["histogram"]))-r["sum_pip"])>2e-5:raise ValueError("Reported source PIP sum disagrees with count distribution")
    cmp=[]
    for v in ("2.0","2.2"):
        a=root/"direct-final"/v/"qtl-three-prior";b=root/"direct-final"/v/"qtl-three-prior-inverted"
        p,q=filemap(a),filemap(b);ids1=set((a/"model_set").read_text().splitlines());ids2=set((b/"model_set").read_text().splitlines())
        if p.keys()!=q.keys() or ids1!=ids2:raise ValueError("Reordering and simultaneous sign reversal changed source credible set")
        err=max(abs(x-y) for snp in p for x,y in zip(p[snp],q[snp]))
        if err>2e-6:raise ValueError("Signed-order control changed the posterior beyond source output precision")
        cmp.append(dict(release=v,variants=len(p),field_comparisons=2*len(p),max_absolute_difference=err,exact_selected_ids=True))
    old=[]
    for case in ("ddb1-one","igap-one","qtl-one"):
        orig=root/"direct-final";a,b=orig/"1.0"/case,orig/"2.0"/case
        p,q=filemap(a),filemap(b);assert p.keys()==q.keys()
        old.append(dict(case=case,variants=len(p),credible_sets_identical=(a/"model_set").read_bytes()==(b/"model_set").read_bytes(),
            max_posterior_difference=max(abs(x-y) for k in p for x,y in zip(p[k],q[k]))))
    u="https://hpc.nih.gov/apps/caviar.html";response=requests.get(u,timeout=45);response.raise_for_status()
    page=response.text;expected=["DDB1.top100.sig.SNPs.ld","Total=5051","Total Likelihood= 4.552733e+48 SNP=100","56 5.000000e-01","53 9.999984e-01"]
    if not all(x in page for x in expected):raise ValueError("NIH external benchmark changed")
    text=(root/"direct-final/2.0/ddb1-two/console.txt").read_text()
    lookup=lambda pat:re.search(pat,text).group(1)
    if not all(x in text for x in ("reach=100","Total=5051","56 5.000000e-01","53 9.999984e-01")):raise ValueError("NIH DDB1 ranking mismatch")
    nih=dict(url=u,observed_page_sha256=shabytes(response.content),external_bins=100,configurations=5051,selected_indices_zero_based=[56,53],
        printed_selected_cumulative_mass=[.5,.9999984],all_selected_indices_and_masses_match=True,
        published_console_total_likelihood=4.552733e48,current_console_total_likelihood=float(lookup(r"Total Likelihood=\s*(\S+)")),
        likelihood_matches=False,version="2.0",external_build_and_linked_libraries_unavailable=True)
    named=("ddb1-one","ddb1-two","igap-one","igap-two","qtl-one","qtl-two")
    files={}
    for r in rows:
        if r["name"] not in named:continue
        source=root/"direct-final"/r["release"]/r["name"]
        prefix=r["status"]+"/"+r["release"]+"/"+r["name"]+"/"
        files[prefix+"source-status.json"]=(json.dumps(r,sort_keys=True,separators=(",",":"))+"\n").encode()
        for p in sorted(source.glob("model*")):
            if p.name not in {"model.log","model_post","model_set","model_hist"}:raise ValueError("Unexpected scientific data member")
            files[prefix+p.name]=p.read_bytes()
    retained.mkdir(exist_ok=True,parents=True);archive=retained/"CAVIAR-DDB1-IGAP-CARDIOGENICS-v1.tar.gz"
    if not archive.is_file():
        temp=archive.with_suffix(".part")
        with temp.open("xb") as f,gzip.GzipFile(fileobj=f,mode="wb",mtime=0,filename="") as gz,tarfile.open(fileobj=gz,mode="w") as t:
            for n,b in sorted(files.items()):
                m=tarfile.TarInfo(n);m.size=len(b);m.mode=0o600;t.addfile(m,io.BytesIO(b))
        temp.chmod(0o600);temp.replace(archive)
    with tarfile.open(archive) as t:
        if len(files)!=len(t.getmembers()) or any(t.extractfile(n).read()!=b for n,b in files.items()):raise ValueError("Incomplete measured source archive")
    return dict(status="PASS",original_results=len(rows),reportable=sum(r["status"]=="reportable" for r in rows),
        known_unreportable=[dict(release=r["release"],analysis=r["name"],classification=r["status"]) for r in rows if r["status"]!="reportable"],
        study_date_sensitivity=old,sign_and_order_controls=cmp,independent_NIH_DDB1=nih,
        private_measured_archive=dict(alias="$CAVIAR_RESULTS/"+archive.name,bytes=archive.stat().st_size,sha256=shabytes(archive.read_bytes()),members=len(files),all_members_read_back=True))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--retained",type=Path,default=Path.home()/".local/share/omicsmatic/caviar/disease-and-eqtl-loci")
    a=p.parse_args();a.out.write_text(json.dumps(main(a.root.resolve(),a.retained.expanduser()),indent=2,allow_nan=False)+"\n")
