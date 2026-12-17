"""Compare the packaged R020 command to direct calls on synthetic observations."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def fixture(vocabulary):
    import numpy as np
    import pandas as pd
    import anndata
    rng=np.random.default_rng(2203)
    genes=vocabulary.read_text(encoding="utf8").splitlines()
    cuts=[0,15,30,60,90,120,150,450]
    ages=[]
    for i in range(7):
        ages.extend(np.linspace(cuts[i]+1,cuts[i+1],16+i,dtype=int))
    rng.shuffle(ages)
    n=len(ages)
    obs=pd.DataFrame(dict(organoid_age_days=ages,bio_sample=["b"+str(i%5) for i in range(n)]),
                     index=["obs_%04d"%i for i in range(n)])
    obs["prolif"]=rng.normal(.02,.03,n)
    obs["apoptosis"]=rng.normal(.01,.02,n)
    x=rng.normal(1.5,.02,size=(n,len(genes))).astype(np.float32)
    latent=rng.normal(0,.35,size=(n,4)).astype(np.float32)
    return anndata.AnnData(X=x,obs=obs,var=pd.DataFrame(index=genes),obsm={"X_scpoli":latent})


def compare(args, folder):
    import anndata
    import jax.numpy as jnp
    import numpy as np
    import pandas as pd
    from moscot.problems.time import TemporalNeuralProblem
    from moscot.backends.ott.output import NeuralOutput

    base=fixture(args.genes)
    sample=folder/"synthetic.h5ad"
    base.write_h5ad(sample)
    def run(name, file, mode="script", scores="human", expected=0):
        dest=folder/name
        cmd=[args.java,"-jar",args.jar,"moscot","temporal","--input",file,
             "--python",sys.executable,"--source",args.source,"--marginals",mode,
             "--scores",scores,"--iterations","6","--pretrain-iterations","4","--batch-size","8",
             "--valid-freq","2","--log-freq","1","--out",dest,"--no-config","--no-log"]
        proc=subprocess.run(cmd,capture_output=True,timeout=1200)
        message=(proc.stdout+proc.stderr).decode(errors="replace")
        if expected:
            assert (dest/"analysis-status.json").exists() and not list(dest.glob("*.tsv"))
            assert ("SKIP3" if expected==3 else "FAIL2") in message
        if proc.returncode!=expected:
            raise AssertionError((name, proc.returncode, message[-1600:]))
        return dest
    run("missing",folder/"absent.h5ad",expected=3)
    bad=base.copy()
    bad.obs.iloc[0,bad.obs.columns.get_loc("organoid_age_days")]=451
    bad.write_h5ad(folder/"bad.h5ad")
    run("invalid",folder/"bad.h5ad",expected=2)
    bins=[15,30,60,90,120,150,450]
    records={}
    for mode,scores in (("script","human"),("formula","provided")):
        root=run(mode,sample,mode,scores)
        def read(name):
            return pd.read_csv(root/(name+".tsv"),sep="\t",float_precision="round_trip")
        a=anndata.read_h5ad(sample)
        obs=a.obs
        obs["binned_ages"]=np.asarray(bins)[np.searchsorted(bins,obs.organoid_age_days)]
        model=TemporalNeuralProblem(a)
        if mode=="script":
            model=model.score_genes_for_marginals(gene_set_proliferation="human",
                gene_set_apoptosis="human",proliferation_key="prolif")
        else:
            model.proliferation_key="prolif"
            model.apoptosis_key="apoptosis"
        obs["marginals"]=np.exp(4*(obs.prolif-obs.apoptosis))
        obs["norm"]=obs.marginals/obs.groupby("binned_ages").marginals.transform("sum")
        model=model.prepare(time_key="binned_ages",joint_attr="X_scpoli",
            **({"a":"norm","b":"norm"} if mode=="formula" else {}))
        cells=read("cells")
        np.testing.assert_array_equal(cells.cell,obs.index)
        columns=["organoid_age_days","binned_ages","prolif","apoptosis","marginals","norm"]
        np.testing.assert_allclose(cells.iloc[:,1:],obs[columns],rtol=1e-10,atol=1e-12)
        masses=read("masses")
        assert len(masses)==228
        for s,t in zip(bins,bins[1:]):
            sub=model[(s,t)]
            for side,values,group in (("source",sub.a,s),("target",sub.b,t)):
                part=masses[(masses.source==s)&(masses.target==t)&(masses.side==side)]
                idx=obs.binned_ages==group
                np.testing.assert_array_equal(part.cell,obs.index[idx])
                np.testing.assert_allclose(part.mass,np.ravel(values),rtol=1e-10)
                if mode=="formula":
                    np.testing.assert_allclose(part.mass,obs.norm[idx],rtol=1e-10)
                elif side=="target":
                    np.testing.assert_allclose(part.mass,1/idx.sum(),rtol=1e-10)
                elif np.allclose(part.mass,obs.norm[idx]):
                    raise AssertionError("Unexpected use of stored weights")
        model=model.solve(iterations=6,pretrain_iters=4,compute_wasserstein_baseline=False,
            batch_size=8,valid_freq=2,log_freq=1,patience=100,pretrain=True,train_size=1)
        disp=read("displacements")
        np.testing.assert_array_equal(disp.cell,obs.index)
        train=read("training")
        n=0
        for s,t in list(model):
            solution=model[(s,t)].solution
            assert isinstance(solution,NeuralOutput)
            for phase,metrics in solution.training_logs.items():
                for metric,values in metrics.items():
                    values=np.atleast_1d(values)
                    part=train[(train.source==s)&(train.target==t)&(train.phase==phase)&(train.metric==metric)]
                    np.testing.assert_array_equal(part["index"],np.arange(len(values)))
                    np.testing.assert_allclose(part.value,np.asarray(values),rtol=2e-5,atol=2e-6)
                    n+=len(values)
        assert n==len(train) and n>0
        ref=np.empty_like(a.obsm["X_scpoli"])
        for i,group in enumerate(bins):
            k=min(i,5)
            sol=model[(bins[k],bins[k+1])].solution
            mask=obs.binned_ages.values==group
            z=jnp.array(a.obsm["X_scpoli"][mask].copy())
            ref[mask]=np.asarray(sol.pull(z)-z)
        assert np.isfinite(ref).all()
        np.testing.assert_allclose(disp.iloc[:,1:],ref,rtol=2e-5,atol=2e-6)
        records[mode]=dict(cells=len(cells),maps=len(list(model)),scores=scores,
            scalar_displacements=ref.size,training_statistics=n,effective_masses=len(masses))
    return records

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","source","genes","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    for name,value in vars(args).items():
        setattr(args,name,value.absolute())
    if not __debug__ or args.out.exists(): raise ValueError("Use standard interpreter checks and a new destination")
    assert sha(args.genes)=="5dde6a8f8ec85f825b1d754d669d15d654452092d2ad4a358b678426e32a85fe"
    lines=sorted(sha(f)+"\t"+f.relative_to(args.source).as_posix()+"\n"
        for f in args.source.rglob("*") if f.is_file() and (f.suffix in {".py",".txt"} or f.name=="py.typed"))
    tree=hashlib.sha256("".join(lines).encode()).hexdigest()
    assert len(lines)==65 and tree=="2bf5e3307df8701c5d1de2724bcedc310ec75ef0b6e07036b437f4b4b584d373"
    sys.path.insert(0,str(args.source.parent))
    os.environ.update(JAX_PLATFORMS="cpu",JAX_ENABLE_X64="0",FLAX_RETURN_FROZENDICT="true",
        OMP_NUM_THREADS="1",NUMBA_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as temp:
        records=compare(args,Path(temp))
    report=dict(jar_sha256=sha(args.jar),source_sha256=tree,genes_sha256=sha(args.genes),
        fixture="Synthetic, uneven groups, 6 training and 4 pretraining iterations",
        results=records,missing_input_exit=3,invalid_age_exit=2)
    with args.out.open("x",encoding="utf8") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")

if __name__=="__main__":
    main()
