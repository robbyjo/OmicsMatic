"""Score public MRI models on synthetic genotypes and check published SCZ variance control."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np
import pandas as pd


def build_panel(d, tag, model):
    # Independent uncompressed BGEN 1.2 writer. First ID differs from the model rsID.
    rng = np.random.default_rng(19106)
    names = ["S%03d" % i for i in range(20)]
    n = len(names)
    def word(s):
        b = s.encode()
        return struct.pack("<H", len(b)) + b
    # Include a strongest marker per feature so a small panel also exercises sparse predictors.
    top = {int(np.argmax(np.abs(model[name].to_numpy()))) for name in model.columns[4:]}
    keep = set(model.snpid.iloc[sorted(top)])
    pool = pd.concat([model.iloc[sorted(top)],model.sample(n=2300,random_state=380)])
    pool = pool.drop_duplicates(subset="snpid").iloc[:2300].copy()
    pool = pool.sort_values(["chr","snpid"]).reset_index(drop=True)
    weight = pool.iloc[:,4:].to_numpy(dtype=np.float32, copy=True)
    a0, a1 = [], []
    probs = rng.multinomial(255,[0.5,0.3,0.2],size=(len(pool),n))
    g = (probs[:,:,1]+2*probs[:,:,2])/255.
    ids = b"".join(word(x) for x in names)
    bgen = d / (tag+".bgen")
    with bgen.open("wb") as stream:
        stream.write(struct.pack("<IIII4sIII",28+len(ids),20,len(pool),n,b"bgen",0x80000008,8+len(ids),n))
        stream.write(ids)
        for i, record in enumerate(pool.iloc[:,:4].itertuples(index=False)):
            x, y = record.a0, record.a1
            if i % 2:
                x,y = y,x
            if i % 4 >= 2:
                comp = str.maketrans("ACGT","TGCA")
                x,y = x.translate(comp),y.translate(comp)
            if i % 37 == 0 and record.snpid not in keep:
                x,y = "A","T"
            a0.append(x)
            a1.append(y)
            stream.write(word("internal_"+str(i))+word(record.snpid)+word(str(record.chr)))
            stream.write(struct.pack("<IHIcIc",i+1,2,1,x.encode(),1,y.encode()))
            ploidy = bytearray([2]*n)
            if i % 19 == 0:
                ploidy[0] |= 128
                probs[i,0,:] = 0
                g[i,0] = g[i,1:].mean()
            block = (struct.pack("<IHBB",n,2,2,2) + ploidy + bytes([0,8])
                     + probs[i,:,:2].astype(np.uint8).tobytes())
            stream.write(struct.pack("<I",len(block)))
            stream.write(block)
    return bgen,names,g,weight,(a0,a1),(pool.a0.tolist(),pool.a1.tolist())


def run(inputs, source, dest, command):
    manifest = json.loads(Path(__file__).with_name("reference.json").read_text())
    for name,h in manifest["files"].items():
        if hashlib.sha256((inputs/name).read_bytes()).hexdigest()!=h:
            raise ValueError(f"Restore the pinned public reference {name}")
    if hashlib.sha256(source.read_bytes()).hexdigest()!=manifest["score_script_sha256"]:
        raise ValueError("Restore the pinned run_prs.py")
    spec = importlib.util.spec_from_file_location("brain_reference",source)
    upstream = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(upstream)
    report = {}
    for tag in ("t1","dmri"):
        path = inputs / f"original.{tag}.parquet"
        weights = pd.read_parquet(path)
        bgen,ids,g,coeff,target,current = build_panel(dest,tag,weights)
        upstream.check_direction_and_flip(coeff,target,current)
        # Same product and float32 chunk accumulation as the original scoring worker.
        ref = np.zeros((len(ids),coeff.shape[1]),dtype=np.float32)
        for i in range(0,len(coeff),20):
            ref += np.einsum("ij,jk->ik",g[i:i+20].T,coeff[i:i+20]).astype(np.float32)
        out = dest / tag
        subprocess.run([*command,"score","--weights",path,"--bgen",bgen,"--out",out],check=True,cwd=dest)
        actual = pd.read_csv(out/"predictions.tsv",sep="\t",index_col=0)
        if list(actual.index)!=ids or list(actual.columns)!=list(weights.columns[4:]):
            raise ValueError("Sample or predictor axis changed")
        valid = np.any(coeff!=0,axis=0)
        if not np.array_equal(np.isnan(actual.values),np.broadcast_to(~valid,actual.shape)):
            raise ValueError("Unexpected unavailable score")
        errors = np.abs(ref[:,valid]-actual.values[:,valid])
        np.testing.assert_allclose(actual.values[:,valid],ref[:,valid],rtol=2e-5,atol=1e-6)
        audit = pd.read_csv(out/"variants.tsv",sep="\t")
        if len(audit)!=len(coeff):
            raise ValueError("Variant coverage differs")
        report[tag] = dict(model_rows=len(weights),features=len(valid),scored=int(valid.sum()),
                           genotypes_per_sample=len(g),samples=len(ids),values=int(errors.size),
                           max_absolute_error=float(errors.max()),imputed=int(audit.imputed.sum()),
                           direction=audit.direction.value_counts().to_dict())
        del weights
    ref = pd.read_csv(inputs/"SCZ.sbrainxcan.csv")
    ref[["IDP","z_brainxcan"]].to_csv(dest/"stats.tsv",sep="\t",index=False)
    out = dest/"vc"
    subprocess.run([*command,"calibrate","--input",dest/"stats.tsv","--phi",inputs/"idps-phi.txt",
                    "--n","73173","--h2","0.7261","--out",out],check=True,cwd=dest)
    actual = pd.read_csv(out/"results.tsv",sep="\t")
    if actual.IDP.tolist()!=ref.IDP.tolist() or len(actual)!=327:
        raise ValueError("Published result identifiers differ")
    report["variance_control"] = dict(rows=len(ref))
    for col in ["phi","varz_vc","z_adj_vc","pval_adj_vc"]:
        np.testing.assert_allclose(actual[col],ref[col],rtol=1e-10,atol=1e-14)
        report["variance_control"][col] = float((actual[col]-ref[col]).abs().max())
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path)
    parser.add_argument("source",type=Path)
    parser.add_argument("jar",type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        result = run(args.inputs.resolve(),args.source.resolve(),Path(tmp),[
            "java","-Xmx2300m","-jar",str(args.jar.resolve()),"brainxcan","--no-config","--no-log"])
    print(json.dumps(result,indent=2))
