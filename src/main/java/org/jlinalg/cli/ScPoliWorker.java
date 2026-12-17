/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

final class ScPoliWorker {
    private ScPoliWorker() {}
    static final String SCRIPT="""
        import sys, os, random, importlib.metadata as meta
        from pathlib import Path
        def skip(reason):
            Path("missing.txt").write_text(reason,encoding="utf-8")
            raise SystemExit(3)
        def require(ok,message):
            if not ok: raise ValueError(message)

        for package,version in {"scarches":"0.6.1","scvi-tools":"1.1.2","torch":"2.2.2","anndata":"0.10.8","scanpy":"1.9.8",
                                "numpy":"1.26.4","pandas":"1.5.3","scipy":"1.13.1"}.items():
            try: actual=meta.version(package).split("+")[0]
            except meta.PackageNotFoundError: skip("Missing "+package+". Install the pinned scpoli requirements if permitted")
            if actual!=version: skip("Use "+package+" "+version+" from the scpoli requirements. Found "+actual)

        mode,reference,seed=sys.argv[1:4]
        try:
            import numpy as np, pandas as pd, torch, anndata as ad
            from scipy import sparse
            from scarches.models.scpoli import scPoli
            if mode=="map":
                from atlas import AtlasMapper, prepare_features
                from scipy.spatial import cKDTree
        except (ImportError,OSError) as error:
            skip("Check the isolated scpoli installation. "+str(error))
        torch.set_num_threads(1)
        keys=["snapseed_pca_rss_level_1","snapseed_pca_rss_level_12","snapseed_pca_rss_level_123"]

        def seeded():
            i=int(seed)
            random.seed(i)
            np.random.seed(i)
            torch.manual_seed(i)
        def names(seq):
            return all(isinstance(i,str) and i.strip() and not any(c in i for c in "\\t\\r\\n") for i in seq)
        def read(path):
            a=ad.read_h5ad(path)
            require(a.n_obs and a.n_vars and a.obs_names.is_unique and a.var_names.is_unique,
                    "Use nonempty profiles with unique cell and feature IDs")
            require(names(a.obs_names) and names(a.var_names),"Provide text IDs without tabs or line breaks")
            require("batch" in a.obs and not a.obs.batch.isna().any() and names(a.obs.batch.unique()),"Supply complete string batch IDs")
            require(a.X is not None,"Put prepared count values in X")
            if sparse.issparse(a.X):
                a.X=a.X.tocsr()
                a.X.sum_duplicates()
                a.X.eliminate_zeros()
                data=a.X.data
            else:
                data=a.X
            require(np.isfinite(data).all() and (data>=0).all(),"X must contain finite nonnegative count values")
            a.X=a.X.astype(np.float32)
            return a
        def emit(name,values,ids,n):
            require(values.shape==(len(ids),n) and np.isfinite(values).all(),"Check numerical stability of "+name)
            pd.DataFrame(values,index=ids,columns=["dim_"+str(i+1) for i in range(n)]).to_csv(
                name+".tsv",index_label="id",sep="\\t",lineterminator="\\n",float_format="%.9g")
        def stop(training):
            return dict(early_stopping_metric="val_prototype_loss" if training else "val_loss",mode="min",threshold=0,
                        patience=20 if training else 10,reduce_lr=True,lr_patience=13 if training else 5,lr_factor=.1)
        def save(model,a):
            model.save("model")
            emit("latent",model.get_latent(a,mean=True),a.obs_names,10)
            batch=model.get_conditional_embeddings()
            emit("batches",batch.X,batch.obs_names,5)
        def neighbors(tree,x,path):
            with open(path,"w",encoding="ascii") as f:
                for start in range(0,len(x),1024):
                    dist,indices=tree.query(x[start:start+1024],k=100,workers=1)
                    require(np.isfinite(dist).all(),"Check neighbor distances")
                    np.savetxt(f,indices.astype(np.int64),fmt="%d",delimiter="\\t")

        a=read(reference)
        if sparse.issparse(a.X): a.X=a.X.toarray()
        require(a.n_vars==3000,"Select the 3000 reference features in training order")
        require(np.all(np.asarray(a.X.sum(axis=1)).reshape(-1)>0),"Check zero-count reference cells")
        if mode=="fit":
            for key in keys:
                require(key in a.obs and not a.obs[key].isna().any() and names(a.obs[key].unique()),"Check "+key)
            seeded()
            model=scPoli(adata=a,condition_keys="batch",cell_type_keys=keys,embedding_dims=5,
                         hidden_layer_sizes=[1024],latent_dim=10,unknown_ct_names=["unknown"])
            model.train(unlabeled_prototype_training=False,n_epochs=7,pretraining_epochs=5,
                        early_stopping_kwargs=stop(True),eta=10,alpha_epoch_anneal=100)
            save(model,a)
        else:
            query,model_path=sys.argv[4:6]
            require(len(a)>=100 and "annot_level_2" in a.obs and not a.obs.annot_level_2.isna().any()
                    and names(a.obs.annot_level_2.unique()),"Provide at least 100 reference cells with annot_level_2 labels")
            require(Path(model_path,"var_names.csv").read_text(encoding="utf-8").splitlines()==list(a.var_names),
                    "Reference features or their order differ from the model")
            q=read(query)
            require(not set(a.obs.batch)&set(q.obs.batch),"Use new batch identifiers for the query")
            require(not len(a.obs_names.intersection(q.obs_names)),"Use distinct reference and query cell IDs")
            detected=np.asarray((q.X>0).sum(axis=1)).reshape(-1)
            mask=detected>=200
            require(mask.any(),"No query cells with at least 200 expressed genes")
            pd.DataFrame(dict(cell=q.obs_names,detected=detected,retained=mask)).to_csv("filter.tsv",index=False,sep="\\t")
            q=q[mask].copy()
            shared=a.var_names.intersection(q.var_names)
            require(len(shared)>0,"No shared gene IDs. Check the reference vocabulary")
            pd.DataFrame(dict(feature=a.var_names,present=a.var_names.isin(q.var_names))).to_csv("features.tsv",index=False,sep="\\t")
            q=q[:,shared].copy()
            require(np.all(np.asarray(q.X.sum(axis=1)).reshape(-1)>0),"Query includes cells with no counts after gene matching")
            q.X=sparse.csr_matrix(q.X)
            for key in keys:
                a.obs[key]="unknown"
                q.obs[key]="unknown"
            seeded()
            model=scPoli.load(model_path,a,map_location=torch.device("cpu"))
            q=prepare_features(q,model).copy()
            if sparse.issparse(q.X): q.X=q.X.toarray()
            m=AtlasMapper(model)
            seeded()
            m.map_query(q,retrain="partial",max_epochs=20,batch_size=256,unlabeled_prototype_training=False,
                        n_epochs=10,pretraining_epochs=9,early_stopping_kwargs=stop(False),eta=10,alpha_epoch_anneal=10)
            mapped=m.query_model
            require(m.query_adata.var_names.equals(a.var_names) and m.query_adata.obs_names.equals(q.obs_names),
                    "Mapper changed the reference vocabulary or query order")
            # The mapper samples latent vectors for the graph. The joint embedding uses posterior means.
            ref_z=mapped.get_latent(a)
            query_z=mapped.get_latent(m.query_adata)
            emit("reference-sampled",ref_z,a.obs_names,10)
            emit("query-sampled",query_z,q.obs_names,10)
            emit("reference-mean",mapped.get_latent(a,mean=True),a.obs_names,10)
            save(mapped,m.query_adata)
            cats=pd.get_dummies(a.obs.annot_level_2).columns
            Path("labels.txt").write_text("\\n".join(cats)+"\\n",encoding="utf-8")
            with open("reference-labels.tsv","w",encoding="utf-8") as f:
                for i,c in zip(a.obs_names,a.obs.annot_level_2):
                    f.write(i+"\\t"+c+"\\n")
            Path("query-ids.txt").write_text("\\n".join(q.obs_names)+"\\n",encoding="utf-8")
            tree=cKDTree(ref_z)
            neighbors(tree,ref_z,"reference-neighbors.tsv")
            neighbors(tree,query_z,"query-neighbors.tsv")
            Path("summary.txt").write_text(str(len(q))+"\\n"+str(len(mask)-len(q))+"\\n"+str(3000-len(shared))+"\\n")
        """;
}
