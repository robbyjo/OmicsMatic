"""Retain only public human scientific inputs, fitted null models and scientific results on the authorized host."""
import argparse,gzip,hashlib,io,json,os,tarfile
from pathlib import Path
from original_direct import sha
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);args=a.parse_args();r=args.root.resolve();comparison=json.loads((r/"ORIGINAL-COMPARISON.json").read_text());tag=comparison["jar_sha256"][:12]
    home=Path.home()/".local/share/omicsmatic/rareeffect/source-qualification";home.mkdir(mode=0o700,exist_ok=True,parents=True)
    chosen={}
    for name in ["expression","binary"]:
        group="human-"+name
        for f in ["samples.tsv","LDLR.group","locus.bed","locus.bim","locus.fam","model.rda"]+(["null-phenotype.tsv"] if name=="binary" else []):
            p=r/"measured"/name/f;chosen["inputs/"+name+"/"+f]=p
        for f in ["result_effect.txt","result_h2.txt","result_LDLR_score.txt"]:
            chosen["results/"+name+"/"+f]=r/"direct"/group/f
        chosen["results/"+name+"/prediction-error-variance.tsv"]=r/("packaged-"+tag)/(group+"-fit")/"original/prediction-error-variance.tsv"
        for f in ["unrounded.tsv","genotypes.tsv","variants.tsv","null.tsv"]:chosen["source-values/"+name+"/"+f]=r/"exports"/group/f
    out=home/("ldlr-"+tag+".tar.gz")
    inventory={k:sha(p) for k,p in sorted(chosen.items())}
    if not out.exists():
        tmp=out.with_suffix(".partial")
        with tmp.open("xb") as f,gzip.GzipFile(fileobj=f,mode="wb",filename="",mtime=0) as gz,tarfile.open(fileobj=gz,mode="w|") as tar:
            for name,p in sorted(chosen.items()):
                t=tarfile.TarInfo(name);t.size=p.stat().st_size;t.mode=0o600
                with p.open("rb") as src:tar.addfile(t,src)
        os.chmod(tmp,0o600);tmp.rename(out)
    with tarfile.open(out) as tar:
        assert set(tar.getnames())==set(chosen)
        for name in inventory:
            assert hashlib.file_digest(tar.extractfile(name),"sha256").hexdigest()==inventory[name]
    inv=out.with_suffix(".members.json");inv.write_text(json.dumps(inventory,indent=2)+"\n");inv.chmod(0o600)
    public=dict(status="PASS",private_location="$HOME/.local/share/omicsmatic/rareeffect/source-qualification/"+out.name,archive_sha256=sha(out),archive_bytes=out.stat().st_size,verified_members=len(inventory),scientific_contents="Observed public LDLR genotypes and phenotypes, covariates, two fitted SAIGE step-1 models, group definitions, effect, variance and PRS estimates and original post-collapse arrays. Per-subject results retained only on authorized Linux host.",reference_receipt="ORIGINAL-REFERENCES.json")
    (r/"ORIGINAL-RETENTION.json").write_text(json.dumps(public,indent=2)+"\n")
if __name__=="__main__":main()
