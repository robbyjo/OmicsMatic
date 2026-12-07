"""Compare complete original and packaged CAVIAR outputs on the measured GEUVADIS LDLR locus."""
import argparse,csv,hashlib,json,os,subprocess,tarfile,tempfile
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--work",required=True,type=Path);p.add_argument("--jar",required=True,type=Path)
p.add_argument("--private-dir",required=True,type=Path);p.add_argument("--jar-sha256",required=True);a=p.parse_args()
w=a.work.resolve();jar=a.jar.resolve()
def digest(f):
    h=hashlib.sha256()
    for block in iter(lambda:f.read(1<<20),b""):h.update(block)
    return h.hexdigest()
def sha(f):
    with f.open("rb") as source:return digest(source)
def rows(f):
    with f.open() as s:return list(csv.DictReader(s,delimiter="\t"))
assert sha(jar)==a.jar_sha256
ref=json.loads((w/"ADAPTER-LOCUS.json").read_bytes());n=ref["variants"]
assert n==70 and ref["samples"]==445 and ref["max_abs_z"]>=2
env=os.environ|{"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
products=[];outputs=[]
for v in ("2.0","2.2"):
    for c in (1,2):
        original=w/f"rfit-{v}-{c}"; out=w/f"pack-{a.jar_sha256[:10]}-{v}-{c}"
        if not out.exists():
            cmd=["java","-jar",str(jar),"caviar","original","--z",str(w/"inputs/z.tsv"),"--ld",str(w/"inputs/locus.ld"),
                 "--ld-variants",str(w/"inputs/ld-variants.tsv"),"--profile","p104" if c==1 else "standard",
                 "--model-version",v,"--max-causal",str(c),"--out",str(out)]
            with (w/(out.name+".log")).open("wb") as log:subprocess.run(cmd,check=True,stdout=log,stderr=log,env=env)
        assert json.loads((out/"analysis-status.json").read_bytes())["status"] in ("completed","completed-with-warnings")
        direct_files=[original/("caviar"+s) for s in ("_set","_post","_hist",".log")]
        for f in direct_files:
            assert f.read_bytes()==(out/"original"/f.name).read_bytes(),f.name
        raw=[l.split() for l in (original/"caviar_post").read_text().splitlines()]
        if raw[0][0]=="SNP_ID":raw=raw[1:]
        ids=(original/"caviar_set").read_text().splitlines()
        saved=rows(out/"posterior.tsv"); cs=rows(out/"credible-set.tsv"); hist=rows(out/"count-histogram.tsv")
        assert len(saved)==len(raw)==n and [r["rsid"] for r in cs]==ids
        assert [r["rsid"] for r in saved]==[r[0] for r in raw]
        for r,s in zip(saved,raw):
            assert [float(r["set_weight"]),float(r["causal_posterior"])]==list(map(float,s[1:]))
            assert (r["selected"]=="true")==(s[0] in ids)
        expected=list(map(float,(original/"caviar_hist").read_text().split()))
        assert [(int(r["causal_count"]),float(r["posterior"])) for r in hist]==list(enumerate(expected))
        summary,=rows(out/"summary.tsv")
        assert int(summary["variants"])==n and int(summary["max_causal"])==c and int(summary["credible_set_size"])==len(ids)
        assert abs(float(summary["selected_set_weight"])-sum(float(r["set_weight"]) for r in saved if r["selected"]=="true"))<1e-12
        products+=direct_files+[out/"original"/f.name for f in direct_files]+[out/f for f in ("posterior.tsv","credible-set.tsv","count-histogram.tsv","summary.tsv")]
        outputs.append(dict(version=v,max_causal=c,variants=n,selected=len(ids),normalized_weight=float(summary["selected_set_weight"]),
                       null_posterior=expected[0],highest_marginal=max(float(r["causal_posterior"]) for r in saved),
                       identical_original_files=4,exact_posterior_numbers=2*n,exact_count_probabilities=len(hist),variant_selection_flags=n))
proof=dict(status="PASS",jar_sha256=a.jar_sha256,case_count=len(outputs),comparisons=outputs)
(w/"ADAPTER-HUMAN.json").write_text(json.dumps(proof,indent=2)+"\n")
prep=json.loads((w/"ADAPTER-PREPARE-LD.json").read_bytes())
assert prep["jar_sha256"]==a.jar_sha256 and prep["exact_original_labelled_bytes"] and prep["matched_matrix_cells"]==4900
pd=w/"plink"; package=pd/("package-"+a.jar_sha256[:10])
prep_inputs=["dosage.bed","dosage.bim","dosage.fam","geuvadis.vcf","effect-alleles","pairs.ld","original.z","original.ld","original-labelled.tsv"]
prep_outputs=["source-labelled.tsv","keyed-ld.tsv","locus.ld","locus.z","ld-variants.tsv"]
files=([w/"ADAPTER-LOCUS.json",w/"ADAPTER-PREPARE-LD.json"]+sorted((w/"inputs").iterdir())+products+
       [pd/f for f in prep_inputs]+[package/f for f in prep_outputs])
os.umask(0o077)
dest=a.private_dir.resolve();dest.mkdir(parents=True,exist_ok=True)
members={str(x.relative_to(w)):[x.stat().st_size,sha(x)] for x in files}
def verify(path):
    with tarfile.open(path,"r:gz") as t:
        assert set(t.getnames())==set(members) and len(t.getnames())==len(members)
        for f in t.getmembers():
            with t.extractfile(f) as source:assert [f.size,digest(source)]==members[f.name]
archive=dest/("geuvadis-ldlr-"+a.jar_sha256[:10]+".tar.gz")
if not archive.exists():
    with tempfile.NamedTemporaryFile(dir=dest,delete=False) as f:tmp=Path(f.name)
    try:
        with tarfile.open(tmp,"w:gz") as t:
            for f in files:t.add(f,arcname=str(f.relative_to(w)),recursive=False)
        verify(tmp);os.link(tmp,archive)
    finally:tmp.unlink(missing_ok=True)
verify(archive)
(dest/("inventory-"+a.jar_sha256[:10]+".json")).write_text(json.dumps(members,indent=2)+"\n")
ret=dict(status="PASS",full_private_readback=True,files=len(members),uncompressed_bytes=sum(x[0] for x in members.values()),archive_bytes=archive.stat().st_size,archive_sha256=sha(archive))
(w/"ADAPTER-RETENTION.json").write_text(json.dumps(ret,indent=2)+"\n")
print(proof);print(ret)
