"""Compare scPoli fit and HNOCA projection with independent Python fits on synthetic cells."""
import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

PINS = {
    "__init__.py": "aab9b6dcfe802a713a84904690c9af7fb7f7480d93528199152b3992b7da3aff",
    "mapper.py": "21639ea64d49f80c04d21b37326706228b4fa97639d8156c7b89974197d3e5a4",
    "matching.py": "eb986fe26bdbcfd505c64c699839fac49ea777e4c0f16d79d04c088ff7da6c50",
    "utils.py": "ea6576b4e0e3ea262342a5172150f4c6e9038149607951287769061ba4f14313",
    "wknn.py": "9c0e5a027d36caee9f91224fe2c96ecd99d5ec9c4666ff62557c4ceb6764b9d8"
}

def sha(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def checked(ok, message):
    if not ok:
        raise RuntimeError(message)


def mapper(path):
    for name, expected in PINS.items():
        checked(sha(path/name) == expected, "Check mapper source " + name)
    spec = importlib.util.spec_from_file_location("original_map",path/"__init__.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def fixtures(directory,genes):
    import numpy as np, pandas as pd, anndata as ad
    rng=np.random.default_rng(216)
    keys=["snapseed_pca_rss_level_1","snapseed_pca_rss_level_12","snapseed_pca_rss_level_123"]
    def make(n,query):
        batches=(np.arange(n)//8)%4
        code=np.arange(n)%8
        x=rng.poisson(.31,size=(n,len(genes))).astype('float32')
        for i,z in enumerate(code):
            x[i,32*z:32*z+32]+=rng.poisson(3,32)
        index=("q" if query else "r")
        obs=pd.DataFrame({"batch":[index+str(b) for b in batches]},index=[index+str(i) for i in range(n)])
        if not query:
            for col,div in zip(keys,[4,2,1]):
                obs[col]=[col[-3:]+str(c//div) for c in code]
            obs['annot_level_2']=pd.Categorical(["G"+str(c//2) for c in code])
        a=ad.AnnData(X=x,obs=obs,var=pd.DataFrame(index=genes))
        if query:
            a.X[0,:]=0
            a.X[0,12:211]=1
            a.X[1,:]=0
            a.X[1,12:212]=1
            a=a[:,::-1][:,:len(genes)-12].copy()
        a.write_h5ad(directory/("query.h5ad" if query else "ref.h5ad"))
    make(576,False)
    make(321,True)


def verify(args, directory):
    import numpy as np
    import pandas as pd
    import torch
    import random
    import anndata as ad
    from scarches.models.scpoli import scPoli
    from scipy.spatial.distance import cdist

    AtlasMapper = mapper(args.mapper).AtlasMapper
    import original_map.wknn as wk
    torch.set_num_threads(1)
    checked(sha(args.genes) == '5dde6a8f8ec85f825b1d754d669d15d654452092d2ad4a358b678426e32a85fe', "Use the atlas gene list")
    checked(sha(args.batches) == 'eb0ecbb95087b51a9c3611d3a32b485fd20608909e08fb9e05054afc9a88b59d', "Use the published sample embedding")
    public = ad.read_h5ad(args.batches)
    checked(public.shape == (396,5) and np.isfinite(public.X).all(), "Sample embedding mismatch")
    genes = args.genes.read_text().splitlines()
    checked(len(genes) == len(set(genes)) == 3000, "Unexpected feature names")
    fixtures(directory, genes)
    result = dict(jar_sha256=sha(args.jar), mapper_sha256=PINS, genes_sha256=sha(args.genes),
                  samples_sha256=sha(args.batches), public_embedding_shape=public.shape, study_cells_run=0,
                  synthetic_reference=576, synthetic_query=321, retained=320, absent_features=12,
                  graph="Exact Euclidean IDs supplied to original HNOCA weights and transfer", checks={})

    def cli(mode, target, *extra, code=0):
        call = [args.java, '-jar', args.jar, 'scpoli', mode, '--reference', directory/'ref.h5ad',
                '--out',directory/target,*extra,'--no-config','--no-log']
        p = subprocess.run(call, cwd=directory, text=True, capture_output=True, errors='replace')
        checked(p.returncode == code, (mode,code,p.returncode,p.stdout[-600:],p.stderr[-800:]))
        if code:
            checked(('SKIP3' if code==3 else 'FAIL2') in (p.stdout+p.stderr), "Missing diagnostic")
        return directory/target

    cli('fit','missing','--python',directory/'missing-python',code=3)
    cli('map','unspecified',code=2)
    result.update(missing_runtime_exit=3, missing_neighbor_choice_exit=2)
    train = cli('fit','fit','--python',sys.executable)
    transfer = cli('map','map','--python',sys.executable,'--query',directory/'query.h5ad',
                   '--trusted-model',train/'model','--mapper',args.mapper,'--neighbors','exact')

    def table(p):
        return pd.read_csv(p,sep='\t',index_col=0)
    def compare(p, ids, expected):
        got = table(p)
        checked(list(got.index)==list(ids), "Wrong order for "+p.name)
        np.testing.assert_allclose(got.values, expected, atol=1.e-6,rtol=1.e-6)
        result['checks'][p.parent.name+'/'+p.name] = dict(
            count=int(got.size),max_abs_error=float(np.max(np.abs(got.values-expected))))

    def seed(i=333):
        random.seed(i); np.random.seed(i); torch.manual_seed(i)
    keys=["snapseed_pca_rss_level_1","snapseed_pca_rss_level_12","snapseed_pca_rss_level_123"]
    def read(f):
        return ad.read_h5ad(f)
    def stop(metric):
        return dict(early_stopping_metric=metric,mode="min",threshold=0,patience=20 if metric=="val_prototype_loss" else 10,reduce_lr=True,lr_patience=13 if metric=="val_prototype_loss" else 5,lr_factor=.1)
    def fit(a):
        seed()
        model=scPoli(adata=a,condition_keys="batch",cell_type_keys=keys,embedding_dims=5,latent_dim=10,hidden_layer_sizes=[1024],unknown_ct_names=["unknown"])
        model.train(n_epochs=7,pretraining_epochs=5,unlabeled_prototype_training=False,eta=10,alpha_epoch_anneal=100,early_stopping_kwargs=stop("val_prototype_loss"))
        return model
    def project(model,q):
        seed()
        m=AtlasMapper(model)
        m.map_query(q,retrain="partial",max_epochs=20,batch_size=256,unlabeled_prototype_training=False,n_epochs=10,pretraining_epochs=9,early_stopping_kwargs=stop("val_loss"),eta=10,alpha_epoch_anneal=10)
        return m

    a = read(directory/'ref.h5ad')
    model = fit(a)
    model.save(str(directory/'standalone'))
    compare(train/'latent.tsv',a.obs_names,model.get_latent(a,mean=True))
    emb = model.get_conditional_embeddings()
    compare(train/'batches.tsv',emb.obs_names,emb.X)
    a = read(directory/'ref.h5ad')
    original = read(directory/'query.h5ad')
    mask = table(transfer/'filter.tsv')
    detected = np.count_nonzero(original.X,axis=1)
    checked(np.array_equal(mask.index,original.obs_names) and list(detected[:2])==[199,200], "Check filter input")
    np.testing.assert_array_equal(mask.detected, detected)
    np.testing.assert_array_equal(mask.retained, np.arange(321)>0)
    features = table(transfer/'features.tsv')
    checked(list(features.index)==genes, "Wrong vocabulary")
    np.testing.assert_array_equal(features.present,np.arange(3000)>=12)
    # Construct the aligned input independently of the mapper's sparse preprocessing.
    q = ad.AnnData(original.to_df().iloc[1:].reindex(columns=genes,fill_value=0).astype(np.float32),
                   obs=original.obs.iloc[1:].copy())
    for key in keys:
        a.obs[key] = q.obs[key] = 'unknown'
    seed()
    model = scPoli.load(str(directory/'standalone'),a,map_location=torch.device('cpu'))
    m = project(model,q)
    zref = m.query_model.get_latent(a)
    zq = m.query_model.get_latent(m.query_adata)
    compare(transfer/'reference-sampled.tsv',a.obs_names,zref)
    compare(transfer/'query-sampled.tsv',q.obs_names,zq)
    compare(transfer/'reference-mean.tsv',a.obs_names,m.query_model.get_latent(a,mean=True))
    compare(transfer/'latent.tsv',q.obs_names,m.query_model.get_latent(m.query_adata,mean=True))
    emb = m.query_model.get_conditional_embeddings()
    compare(transfer/'batches.tsv',emb.obs_names,emb.X)

    def graph(name,z):
        distances = cdist(z,zref)
        idx = np.argsort(distances,axis=1)[:,:100]
        actual = np.loadtxt(transfer/(name+'-neighbors.tsv'),dtype=int)
        np.testing.assert_array_equal(actual, idx)
        return wk.nn2adj((np.take_along_axis(distances,idx,axis=1),idx),n1=len(z),n2=len(zref))

    # Isolate the released CPU tuple-order issue. Supply only the two neighbor
    # graphs. The original library still computes all intersections and scores.
    two = [graph("query",zq),graph("reference",zref)]
    with patch.object(wk,"build_nn",side_effect=two) as graph_builder:
        w = wk.get_wknn(zref,zq,k=100,weighting_scheme='jaccard_square',query2ref=True,ref2query=False)
        checked(graph_builder.call_count == 2, "Unexpected neighbor calls")
    report = wk.transfer_labels(a,m.query_adata,w,label_key='annot_level_2')
    labels = list(pd.get_dummies(a.obs.annot_level_2).columns)
    long = pd.read_csv(transfer/'scores.tsv',sep='\t')
    actual = long.pivot(index="cell",columns="label",values="score").reindex(index=q.obs_names,columns=labels).fillna(0)
    expected = report[labels]
    np.testing.assert_allclose(actual.values,expected.values,atol=1.e-12,rtol=0)
    best = table(transfer/'predictions.tsv')
    np.testing.assert_array_equal(best.index,report.index)
    np.testing.assert_array_equal(best.best_label,report.best_label)
    np.testing.assert_allclose(best.best_score,report.best_score,atol=1.e-12,rtol=0)
    np.testing.assert_array_equal(best.tied,expected.eq(expected.max(axis=1),axis=0).sum(axis=1)>1)
    result.update(neighbor_ids=int((len(zq)+len(zref))*100), label_scores=int(actual.size),
                  label_matches=len(best), max_score_error=float(np.max(np.abs(actual.values-expected.values))))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('java','jar','genes','batches','out','mapper'):
        parser.add_argument('--'+name,type=lambda f: Path(f).resolve(),required=True)
    args = parser.parse_args()
    checked(os.environ.get("PYTHONHASHSEED") == "0", "Set PYTHONHASHSEED=0 before starting Python")
    os.environ.update(CUDA_VISIBLE_DEVICES="",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",NUMBA_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as td:
        result = verify(args,Path(td))
    args.out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print("All 320 synthetic labels and 1,280 scores checked.")


if __name__ == "__main__":
    main()
