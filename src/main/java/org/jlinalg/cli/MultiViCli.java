/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R021 paired nuclear RNA and chromatin accessibility embedding with original scvi-tools. */
final class MultiViCli {
    private MultiViCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    multivi embed --rna RNA.h5ad --atac ATAC.h5ad --python FILE --epochs N --latent N --out NEW
                      Use trusted paired, cells-by-features AnnData count matrices and scvi-tools 1.4.0.
                      Optional --rna-layer NAME and --atac-layer NAME select raw counts instead of X.
                      --align ordered|by-id requires equal cell sets. Default ordered requires identical order.
                      --batch-key NAME uses the RNA obs column. Default is a single batch.
                      --batch-size 128 --seed 0 --timeout 3600. CPU, fixed epochs, joint posterior means and variances.
                      SKIP3 missing input or runtime. FAIL2 invalid pairing, counts, training or output.
                      Inspect WARNINGS.md, history.tsv and runtime.log. See docs/literature/multivi.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("embed")) throw new IOException("Choose embed");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("rna","atac","python",
                    "epochs","latent","rna-layer","atac-layer","align","batch-key","batch-size","seed","timeout","out"));
            return VariantScoreAnalysis.execute("multivi","embed",opts,out,err,
                    (dir,m,w)->embed(opts,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See multivi --help.");
            return 2;
        }
    }

    static int seed(String s) throws IOException {
        try {
            int i=Integer.parseInt(s);
            if (i>=0) return i;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Choose an integer --seed in [0,2147483647]");
    }

    private static String optional(Map<String,String> opts,String key) throws IOException {
        if (!opts.containsKey(key)) return "";
        String v=opts.get(key);
        if (v.isBlank() || v.chars().anyMatch(Character::isISOControl)) throw new IOException("Invalid --"+key);
        return v;
    }

    private static void embed(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w) throws Exception {
        int epochs=positive(FollowupSupport.required(opts,"epochs"),"epochs");
        int latent=positive(FollowupSupport.required(opts,"latent"),"latent");
        int size=positive(opts.getOrDefault("batch-size","128"),"batch-size");
        int timeout=positive(opts.getOrDefault("timeout","3600"),"timeout");
        int seed=seed(opts.getOrDefault("seed","0"));
        String align=opts.getOrDefault("align","ordered");
        if (!Set.of("ordered","by-id").contains(align)) throw new IOException("Choose --align ordered or by-id");
        String batch=optional(opts,"batch-key"), rLayer=optional(opts,"rna-layer"), aLayer=optional(opts,"atac-layer");
        var rna=input(opts,"rna");var atac=input(opts,"atac");
        if (Files.isSameFile(rna.path(),atac.path()) || rna.sha256().equals(atac.sha256()))
            throw new IOException("Supply distinct RNA and ATAC matrices");
        Path runtime=Path.of(opts.getOrDefault("python","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(runtime) || !Files.isExecutable(runtime))
            throw new VariantScoreAnalysis.Unavailable("Supply --python from a trusted scvi-tools 1.4.0 environment. See docs/literature/multivi.md");
        Path stage=Files.createDirectory(dir.resolve("fit"));
        Path script=Files.writeString(stage.resolve("embed.py"),SCRIPT);
        Path log=dir.resolve("runtime.log");
        int rc=process(List.of(runtime.toString(),"-I","-B","-X","utf8",script.toAbsolutePath().toString(),
                rna.path().toString(),atac.path().toString(),rLayer,aLayer,batch,align,
                Integer.toString(epochs),Integer.toString(latent),Integer.toString(size),Integer.toString(seed)),
                log,stage,timeout);
        if (rc==3) throw new VariantScoreAnalysis.Unavailable("Check the pinned MultiVI runtime and layers. "+diagnostic(log));
        if (rc!=0) throw new IOException("MultiVI failed. Verify the counts, IDs, settings and memory. "+diagnostic(log));
        rna.check();atac.check();
        int n=audit(stage,latent,epochs);
        for (String key:List.of("joint.tsv","variance.tsv","cells.tsv","history.tsv","versions.tsv"))
            Files.move(stage.resolve(key),dir.resolve(key));
        m.put("engine","scvi-tools 1.4.0 MULTIVI");m.put("cells",n);m.put("latent_dimensions",latent);
        m.put("epochs",epochs);m.put("seed",seed);m.put("batch_size",size);m.put("align",align);
        m.put("rna_sha256",rna.sha256());m.put("atac_sha256",atac.sha256());
        m.put("rna_layer",rLayer);m.put("atac_layer",aLayer);m.put("batch_key",batch);
        m.put("adapter_sha256",FollowupSupport.hash(script));
        FollowupSupport.removeTree(stage);
        w.add("R021 reports scVI 0.6.8, whose published Python wheel lacks MultiVI. This run uses scvi-tools 1.4.0 with user-selected settings.");
        if (align.equals("by-id")) w.add("ATAC rows were aligned to RNA IDs. Inspect the original one-based row numbers in cells.tsv.");
        if (batch.isEmpty()) w.add("All cells were modeled as one batch. Use --batch-key to specify a known RNA obs batch column.");
        if (epochs<50) w.add("Fewer than 50 epochs were requested. The original default KL warm-up spans 50 epochs.");
        w.add("All paired cells were used for training. Review history.tsv, runtime.log and seed sensitivity before interpreting the embedding.");
    }

    static int audit(Path stage,int latent,int epochs) throws IOException {
        var ids=new HashSet<String>();
        var rows=new HashSet<Integer>();
        try (var cells=open(stage.resolve("cells.tsv"),"cell_id","rna_row","atac_row","rna_features","atac_features");
             var means=open(stage.resolve("joint.tsv"),"cell_id");
             var vars=open(stage.resolve("variance.tsv"),"cell_id")) {
            List<String> columns=means.getHeaderNames();
            if (columns.size()-1!=latent || !columns.get(0).equals("cell_id") || !columns.equals(vars.getHeaderNames()))
                throw new IOException("Invalid dimensions or columns in posterior matrices");
            for (int i=1;i<=latent;i++) if (!columns.get(i).equals("z"+i))
                throw new IOException("Inconsistent posterior component order");
            var mu=means.iterator();
            var v=vars.iterator();
            for (var row:cells) {
                String id=field(row,"cell_id");
                if (!ids.add(id) || positive(field(row,"rna_row"),"rna_row")!=ids.size())
                    throw new IOException("Check ordered unique RNA cell identifiers");
                int a=positive(field(row,"atac_row"),"atac_row");
                if (!rows.add(a)) throw new IOException("Duplicate or invalid ATAC row");
                positive(field(row,"rna_features"),"rna_features");
                positive(field(row,"atac_features"),"atac_features");
                if (!mu.hasNext() || !v.hasNext()) throw new IOException("Incomplete posterior matrix");
                var mean=mu.next(); var variance=v.next();
                if (!id.equals(field(mean,"cell_id")) || !id.equals(field(variance,"cell_id")))
                    throw new IOException("Posterior cell IDs disagree with the pairing");
                for (int i=1;i<=latent;i++) {
                    number(mean.get(i),"posterior mean");
                    if (number(variance.get(i),"posterior variance")<=0) throw new IOException("Nonpositive posterior variance");
                }
            }
            if (ids.isEmpty() || Collections.max(rows)!=ids.size() || mu.hasNext() || v.hasNext())
                throw new IOException("Cells and posterior dimensions disagree");
        }
        try (var h=open(stage.resolve("history.tsv"),"epoch","loss")) {
            int n=0;
            for (var row:h) {
                if (positive(field(row,"epoch"),"epoch")!=++n) throw new IOException("History epochs out of order");
                number(field(row,"loss"),"training loss");
            }
            if (n!=epochs) throw new IOException("Training did not complete the requested epochs");
        }
        return ids.size();
    }

    private static final String SCRIPT = """
            import sys, os, csv
            from importlib.metadata import version, PackageNotFoundError
            from pathlib import Path

            for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
                os.environ[key]="1"
            os.environ["CUDA_VISIBLE_DEVICES"]=""
            os.environ["MPLCONFIGDIR"]=str(Path("mpl").absolute())
            os.environ.setdefault("NUMBA_CACHE_DIR",str(Path("numba").absolute()))

            def missing(message):
                print(message, file=sys.stderr)
                sys.exit(3)

            required={"scvi-tools":"1.4.0","torch":"2.8.0","anndata":"0.11.4","mudata":"0.3.2",
                      "lightning":"2.5.5","numpy":"2.2.6","scipy":"1.15.3","pandas":"2.2.3"}
            try:
                for key,expected in required.items():
                    if version(key).split("+")[0]!=expected:
                        missing(f"Use {key}=={expected} as specified in multivi/requirements.txt")
                import anndata as ad
                import numpy as np
                import pandas as pd
                import scipy.sparse as sp
            except (ImportError,PackageNotFoundError,OSError) as e:
                missing("Install the tested MultiVI environment. "+str(e))

            rp,ap,rl,al,batch,align=sys.argv[1:7]
            epochs,latent,size,seed=map(int,sys.argv[7:11])
            def check(ok,why):
                if not ok:
                    raise ValueError(why)

            def matrix(path,layer,label):
                data=ad.read_h5ad(path)
                check(data.n_obs>1 and data.n_vars>0,"Supply at least two paired cells and nonempty "+label+" features")
                for index in (data.obs_names,data.var_names):
                    check(index.is_unique,"Duplicate IDs in "+label)
                    check(all(isinstance(x,str) and x.strip() and x.isprintable() for x in index),
                          "Use nonempty printable cell and feature IDs in "+label)
                if layer and layer not in data.layers:
                    missing(f"Supply the requested {label} layer {layer}")
                x=data.layers[layer] if layer else data.X
                check(x is not None,label+" counts missing. Check the layer name")
                values=x.data if sp.issparse(x) else x
                check(values.dtype.kind in "bifu",label+" requires numerical counts")
                check(np.isfinite(values).all() and (values>=0).all() and np.all(values==np.floor(values)),
                      label+" requires finite nonnegative integer counts")
                if sp.issparse(x):
                    check(x.has_canonical_format,label+" requires canonical sparse counts without duplicate entries")
                x=sp.csr_matrix(x,dtype=np.float32)
                x.eliminate_zeros()
                check(np.isfinite(x.data).all() and (np.diff(x.indptr)>0).all(),
                      label+" has empty cells or unrepresentable counts. Use fully paired nonempty cells")
                obs=pd.DataFrame(index=data.obs_names.copy())
                if label=="RNA" and batch:
                    if batch not in data.obs:
                        missing("Supply RNA obs column "+batch)
                    labels=data.obs[batch]
                    check(not labels.isna().any() and all(str(x).strip() for x in labels),"Missing batch values")
                    obs["batch"]=pd.Categorical(labels).remove_unused_categories()
                return ad.AnnData(x,obs=obs,var=pd.DataFrame(index=data.var_names.copy()))

            rna=matrix(rp,rl,"RNA")
            atac=matrix(ap,al,"ATAC")
            order=atac.obs_names.get_indexer(rna.obs_names)
            check(rna.n_obs==atac.n_obs and np.all(order>=0),"RNA and ATAC cell sets differ")
            if not rna.obs_names.equals(atac.obs_names):
                check(align=="by-id","Cell order differs. Inspect IDs before choosing --align by-id")
                atac=atac[order].copy()
            check(rna.obs_names.equals(atac.obs_names),"Cell alignment failed")
            try:
                import mudata as md
                import scvi
                import torch
            except (ImportError,OSError) as e:
                missing("Check the tested CPU runtime. "+str(e))
            torch.set_num_threads(1)
            scvi.settings.seed=seed
            m=md.MuData({"rna":rna,"atac":atac})
            check(m.obs_names.equals(rna.obs_names),"MuData changed cell ordering")
            modalities={"rna_layer":"rna","atac_layer":"atac"}
            if batch:
                modalities["batch_key"]="rna"
            model_class=scvi.model.MULTIVI
            model_class.setup_mudata(m,batch_key="batch" if batch else None,modalities=modalities)
            model=model_class(m,n_latent=latent,fully_paired=True)
            model.train(max_epochs=epochs,accelerator="cpu",devices=1,train_size=1.0,early_stopping=False,
                        batch_size=size,enable_progress_bar=False,deterministic=True)
            means,variances=model.get_latent_representation(modality="joint",return_dist=True)
            check(means.shape==variances.shape==(rna.n_obs,latent),"Unexpected joint embedding shape")
            check(m.obs_names.equals(rna.obs_names),"Model changed cell ordering")
            def table(name,header,rows):
                with open(name+".tsv","x",encoding="utf-8",newline="") as stream:
                    writer=csv.writer(stream,delimiter="\\t",lineterminator="\\n")
                    writer.writerow(header)
                    writer.writerows(rows)

            for name,array in (("joint",means),("variance",variances)):
                table(name,["cell_id"]+["z"+str(i+1) for i in range(latent)],
                      ([key]+row.tolist() for key,row in zip(rna.obs_names,array)))
            table("cells",["cell_id","rna_row","atac_row","rna_features","atac_features"],
                  zip(rna.obs_names,np.arange(1,rna.n_obs+1),order+1,np.diff(rna.X.indptr),np.diff(atac.X.indptr)))
            table("versions",["package","version"],((k,version(k)) for k in sorted(required)))
            history=model.history["train_loss"]
            check(len(history)==epochs and history.shape[1]==1,"Unexpected training history length")
            table("history",["epoch","loss"],enumerate(history.iloc[:,0],start=1))
            """;
}
