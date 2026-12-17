"""Convert a trusted SCimilarity 0.3.0 encoder, or check the Java workflow against released functions."""
import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import ModuleType

import numpy as np
import torch

PIN = "349544ff606d3ae293c76283fb83245cf6539d0a"
HASHES = {
    "nn_models.py": "e7cc296409b451c1abdea915f348d9d70533c4a5eabd830b3892ccbc96b431cb",
    "cell_embedding.py": "4fecd50ccf83cd8c65a723f6e52cd0275e5bd80f8ff07aa54fb5b2209d9243c1",
    "utils.py": "4cf66e1e7a2b721f095f534e08abdb678b73c4002802f5db0aa1000b52b5b408",
}

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def convert(folder, dest):
    # Data-only path. Do not load untrusted checkpoints or fall back to arbitrary pickle.
    genes = (folder/"gene_order.tsv").read_text(encoding="utf-8").splitlines()
    if not genes or len(set(genes)) != len(genes) or any(not s or s != s.strip() or "\t" in s for s in genes):
        raise ValueError("Supply one unique, nonblank symbol per line in gene_order.tsv")
    state = torch.load(folder/"encoder.ckpt", map_location="cpu", weights_only=True)["state_dict"]
    layers = sorted({int(key.split(".")[1]) for key in state if key.startswith("network.")})
    if len(layers)<2 or layers != list(range(len(layers))):
        raise ValueError("Expected contiguous hidden layers and one final linear layer")
    used = set()
    def array(key, shape):
        v = state[key].detach().cpu().numpy()
        if v.shape != shape or v.dtype != np.float32 or not np.isfinite(v).all():
            raise ValueError("Invalid tensor "+key)
        if key.endswith(".running_var") and np.min(v)<0:
            raise ValueError("Invalid batch-normalization variance")
        used.add(key)
        return v
    data=[]
    prev=len(genes)
    for i in layers:
        final=i==layers[-1]
        prefix=f"network.{i}."
        linear=prefix if final else prefix+"1."
        width=state[linear+"weight"].shape[0]
        tensors=[array(linear+"weight",(width,prev)), array(linear+"bias",(width,))]
        if not final:
            tensors.extend(array(prefix+"2."+k,(width,)) for k in ("weight","bias","running_mean","running_var"))
            tensors.append(array(prefix+"3.weight",(1,)))
            used.add(prefix+"2.num_batches_tracked")
        data.append((width,tensors))
        prev=width
    if set(state)-used:
        raise ValueError("Unsupported encoder state fields "+str(sorted(set(state)-used)))
    with dest.open("xb") as f:
        f.write(struct.pack(">8sII",b"SCIE030\x00",len(genes),len(layers)))
        for gene in genes:
            s=gene.encode("utf-8")
            f.write(struct.pack(">H",len(s)))
            f.write(s)
        for width,tensors in data:
            f.write(struct.pack(">I",width))
            for t in tensors:
                f.write(t.astype(">f4",copy=False).tobytes())

def load_sources(source):
    # Load only the hash-pinned modules needed for the comparison.
    pkg=ModuleType("scimilarity")
    pkg.__path__=[]
    sys.modules["scimilarity"]=pkg
    for name,checksum in HASHES.items():
        path=source/name
        if sha(path)!=checksum:
            raise ValueError("Wrong version of "+name)
        spec=importlib.util.spec_from_file_location("scimilarity."+path.stem,path)
        mod=importlib.util.module_from_spec(spec)
        sys.modules[spec.name]=mod
        spec.loader.exec_module(mod)
        setattr(pkg,path.stem,mod)
    return pkg

def read(p):
    with p.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def verify(a,d):
    import anndata as ad
    import pandas as pd
    from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score,pairwise_distances,silhouette_samples
    torch.set_num_threads(1)
    torch.manual_seed(271)
    rng=np.random.default_rng(271)
    package=load_sources(a.source)
    genes=[f"GENE{i:05}" for i in range(5031)]
    encoder=package.nn_models.Encoder(len(genes),latent_dim=12,hidden_dim=[37,23])
    # Exercise learned running statistics, nonconstant scale/shift and both PReLU branches.
    for seq in encoder.network[:-1]:
        with torch.no_grad():
            seq[2].running_mean.uniform_(-.5,.5)
            seq[2].running_var.uniform_(.2,2)
            seq[2].weight.uniform_(.7,1.3)
            seq[2].bias.uniform_(-.3,.3)
            seq[3].weight.fill_(.14)
    encoder.save_state(d/"encoder.ckpt")
    (d/"layer_sizes.json").write_text(json.dumps({k:list(t.shape) for k,t in encoder.state_dict().items()}))
    (d/"gene_order.tsv").write_text("\n".join(genes)+"\n")
    (d/"label_ints.csv").write_text(",0\n0,fixture\n")
    convert(d,d/"model.bin")
    upstream=package.cell_embedding.CellEmbedding(str(d),use_gpu=False)
    ids=[f"c{i}" for i in range(72)]
    columns=list(rng.permutation(genes[:5003]+["EXTRA","EXTRA2"]))
    x=rng.poisson(.4,size=(len(ids),len(columns))).astype("float32")
    x[:,columns.index("EXTRA")]=50000
    data=ad.AnnData(x,obs=pd.DataFrame(index=ids),var=pd.DataFrame(index=columns))
    data.layers["counts"]=x.copy()
    data=package.utils.align_dataset(data,upstream.gene_order)
    assert list(data.var_names)==genes
    data=package.utils.lognorm_counts(data)
    ref=upstream.get_embeddings(data.X,buffer_size=11)
    with (d/"counts.tsv").open("w") as f:
        f.write("\t".join(["cell"]+columns)+"\n")
        np.savetxt(f, np.column_stack([ids,x.astype(int)]),fmt="%s",delimiter="\t")
    def check(dest,cmd,exitcode=0):
        p=subprocess.run([a.java,"-jar",a.jar,"scimilarity",*cmd,"--out",dest,"--no-config","--no-log"],
                         cwd=d,capture_output=True,timeout=180)
        if p.returncode!=exitcode:
            raise RuntimeError((p.stdout+p.stderr)[-1000:])
        assert json.loads((d/dest/"analysis-status.json").read_text())["exit_code"]==exitcode
        if exitcode:
            assert not list((d/dest).glob("*.tsv"))
            assert ("SKIP3" if exitcode==3 else "FAIL2") in (d/dest/"WARNINGS.md").read_text()
    check("embedded",["embed","--model","model.bin","--counts","counts.tsv"])
    rows=read(d/"embedded/embedding.tsv")
    assert [r["cell"] for r in rows]==ids
    observed=np.array([[float(r[f"z{i+1}"]) for i in range(12)] for r in rows])
    err=np.max(np.abs(ref-observed))
    assert err<5e-6,err
    types=np.array(["T","CD4","CD8","B","NK","L"]*12)
    studies=np.array(["M","N","P","Q"]*18)
    clusters=rng.integers(0,6,size=len(ids))
    (d/"ontology.tsv").write_text("child\tparent\nT\tL\nCD4\tT\nCD8\tT\nB\tL\nNK\tL\n")
    with (d/"labels.tsv").open("w") as f:
        f.write("cell\tstudy\ttype\tcluster\n")
        for i in rng.permutation(len(ids)):
            f.write(f"{ids[i]}\t{studies[i]}\t{types[i]}\t{clusters[i]}\n")
    parents={"T":["L"],"CD4":["T","L"],"CD8":["T","L"],"B":["L"],"NK":["L"],"L":[]}
    ari=adjusted_rand_score(studies,clusters)
    nmi=normalized_mutual_info_score(studies,clusters)
    modes={}
    for metric in ["euclidean","cosine"]:
        distances=pairwise_distances(observed,metric=metric)
        batch=silhouette_samples(observed,studies,metric=metric)
        for rule in ["mean","printed"]:
            key=metric+"-"+rule
            check(key,["benchmark","--embedding","embedded/embedding.tsv","--labels","labels.tsv",
                       "--ontology","ontology.tsv","--distance",metric,"--between",rule])
            scores=read(d/key/"silhouettes.tsv")
            assert [r["cell"] for r in scores]==ids
            oracle=[]
            for i,t in enumerate(types):
                same={s for s in parents if s==t or t in parents[s]}
                other=set(parents)-same-set(parents[t])
                own=np.isin(types,list(same))
                own[i]=False
                av=distances[i,own].mean()
                nearest=min((distances[i,types==s].sum()/(np.sum(types==s)-int(rule=="printed")) for s in other),default=np.nan)
                oracle.append((nearest-av)/max(av,nearest))
            expected=np.column_stack([oracle,batch])
            got=np.array([[float(r["type_asw"]),float(r["study_asw"])] for r in scores])
            np.testing.assert_allclose(expected,got,atol=1e-12,rtol=0,equal_nan=True)
            summary=read(d/key/"benchmark.tsv")[0]
            measured=[float(summary[k]) for k in ("type_asw","study_asw","study_ari","study_nmi")]
            np.testing.assert_allclose(measured,[np.nanmean(oracle),np.mean(batch),ari,nmi],atol=1e-12,rtol=0)
            modes[key]=dict(cells=len(ids),undefined_types=int(np.isnan(oracle).sum()),
                            max_error=float(np.nanmax(np.abs(expected-got))))
    check("absent",["embed","--counts","counts.tsv","--model","absent.bin"],3)
    check("invalid",["embed","--counts","counts.tsv","--model","model.bin","--min-overlap","5004"],2)
    return dict(jar_sha256=sha(a.jar),source_commit=PIN,source_sha256=HASHES,fixture="synthetic",
                cells=len(ids),aligned_genes=5003,model_genes=len(genes),embedding_values=ref.size,
                max_error=float(err),metrics=modes,torch_version=torch.__version__,exit_checks=[0,3,2])

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java",default="java")
    p.add_argument("--jar",type=Path)
    p.add_argument("--source",type=Path)
    p.add_argument("--export",type=Path,help="Trusted local model directory for conversion only")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.export:
        if a.source or a.jar:
            p.error("Choose either export or verification")
        convert(a.export,a.out)
        print("Exported SHA-256",sha(a.out))
    else:
        if not (a.source and a.jar):
            p.error("Use --jar and --source for verification")
        a.jar=a.jar.resolve()
        with TemporaryDirectory(prefix="scimilarity-") as tmp:
            result=verify(a,Path(tmp))
        with a.out.open("x",encoding="utf-8") as f:
            json.dump(result,f,indent=2,sort_keys=True)
            f.write("\n")
        print(result)
