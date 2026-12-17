/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** P024. Select a root by correlation with observed Braak stage. */
final class PyMonocleCli {
    private PyMonocleCli() {}
    private static final Map<String,String> FILES=Map.of(
        "_de_genes.py","0ad983a5589b820f77bc605deec728544fa77dda14843792cdbfc8e94c9fdfa9",
        "_learn_graph.py","921d3fea384ee54ccf1ac26e2c661c68f77e0d9812f12cd0da692ff9b8175fb3",
        "_order_cells.py","1f9da8ed9c2bd22d5934f63c53a29d430dc257157698cbc5da555c3e68686552",
        "_stats.py","bbeb0b7bb02bbb1944d969046e915e154c13befd90a7898135d9319b3e5b68b8",
        "_utils.py","7af95f95f7e053d6ab2d8c39a93e42d883fac0c0560ab6e4fc8b9e1ba0103649",
        "_version.py","ae739b3e3b817044ada923b44ba82c752fe8b7c2133908d58fff8fd4b5146298",
        "__init__.py","482976e83e58810c928c86fb115d8c80013f08729d1dced187c6163bb644738e");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    py-monocle search --input cells.h5ad --profile paper|notebook --python FILE
                        --package DIR --out NEW [--seed 42] [--trials N] [--graph reuse|refit]
                        [--timeout-seconds 14400]
                    DIR is the original py_monocle package at a0d77b6. Check BioTuring noncommercial terms.
                    Supply prepared microglia X_umap and numeric Braak, CERAD, dementia, MCI.
                    Paper uses up to 200 roots. Notebook uses 20 plus age and UMAP restrictions.
                    Default reuse fits one graph. Choose refit to repeat the original fit per root.
                    This maximum correlation is calculated on the data used to select the root.
                    SKIP3 missing software or input. FAIL2 invalid analysis. See docs/literature/py-monocle.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("search")) throw new IOException("Select search");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","profile","python","package","out","graph","seed","trials","timeout-seconds"));
            return VariantScoreAnalysis.execute("py-monocle","search",opt,out,err,
                    (dir,m,w)->execute(opt,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See py-monocle --help.");
            return 2;
        }
    }

    private static Path path(Map<String,String> opt,String name) {
        return Path.of(FollowupSupport.required(opt,name)).toAbsolutePath().normalize();
    }

    private static void execute(Map<String,String> opt, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws Exception {
        String profile=FollowupSupport.required(opt,"profile"),method=opt.getOrDefault("graph","reuse");
        if (!Set.of("paper","notebook").contains(profile)) throw new IOException("Select paper or notebook");
        if (!Set.of("reuse","refit").contains(method)) throw new IOException("Select reuse or refit");
        int defaultCount=profile.equals("paper")?200:20;
        int trials=FollowupSupport.integer(opt,"trials",defaultCount,1,1000000);
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",14400,1,604800);
        int seed=FollowupSupport.integer(opt,"seed",42,0,Integer.MAX_VALUE);
        var source=input(opt,"input");
        Path python=path(opt,"python"),pkg=path(opt,"package");
        if (!Files.isRegularFile(python) || !Files.isExecutable(python))
            throw new VariantScoreAnalysis.Unavailable("Supply the isolated Python executable. See py-monocle.md");
        Path verified=Files.createDirectory(dir.resolve("py_monocle"));
        for (var e:FILES.entrySet()) {
            Path file=pkg.resolve(e.getKey());
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable(
                    "Provide "+e.getKey()+" in --package from the licensed py_monocle directory");
            Path local=Files.copy(file,verified.resolve(e.getKey()));
            if (!FollowupSupport.hash(local).equalsIgnoreCase(e.getValue()))
                throw new IOException("Wrong "+e.getKey()+" checksum. Use unmodified py_monocle files at a0d77b6");
        }
        Path runner=dir.resolve("worker.py");
        Files.writeString(runner,WORKER);
        var cmd=List.of(python.toString(),"-s","-B","-X","utf8",runner.toAbsolutePath().toString(),
                source.path().toString(),profile,method,Integer.toString(seed),Integer.toString(trials));
        var builder=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve("search.log").toFile());
        var env=builder.environment();
        env.remove("PYTHONPATH");env.remove("PYTHONHOME");
        env.put("PYTHONHASHSEED","0");env.put("CUDA_VISIBLE_DEVICES","");
        for (String k:List.of("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMBA_NUM_THREADS"))
            env.put(k,"1");
        var process=builder.start();
        try {
            if (!process.waitFor(timeout,java.util.concurrent.TimeUnit.SECONDS))
                throw new IOException("py-monocle timed out. Check available memory and --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue()==3 && Files.isRegularFile(dir.resolve("missing.txt")))
            throw new VariantScoreAnalysis.Unavailable(Files.readString(dir.resolve("missing.txt")));
        if (process.exitValue()!=0) {
            String last="";
            try (var lines=Files.lines(dir.resolve("search.log"))) {
                last=lines.filter(s->!s.isBlank()).reduce((a,b)->b).orElse("no program diagnostic");
            }
            throw new IOException("py-monocle exited "+process.exitValue()+". "+last.substring(0,Math.min(last.length(),800)));
        }
        source.check();
        Files.delete(runner);
        FollowupSupport.removeTree(verified);
        var counts=Files.readAllLines(dir.resolve("summary.txt"));
        if (counts.size()!=5) throw new IOException("Incomplete summary");
        int n=positive(counts.get(0),"cells"), scored=positive(counts.get(1),"scored"),
                article=positive(counts.get(2),"article candidates"), eligible=positive(counts.get(3),"eligible");
        if (scored>n || article>scored || eligible>article || profile.equals("paper") && eligible!=article)
            throw new IOException("Inconsistent eligibility counts");
        var selection=select(dir,n,Math.min(trials,eligible));
        if (selection.trial!=positive(counts.get(4),"winner"))
            throw new IOException("Selected root does not maximize Pearson correlation");
        checkTimes(dir,n,scored,selection);
        try (var result=VariantScoreAnalysis.output(dir,"selection.tsv","trial","root","pearson_r","scored","eligible","ties")) {
            result.printRecord(selection.trial,selection.root,selection.score,scored,eligible,selection.ties);
        }
        Files.delete(dir.resolve("summary.txt"));
        manifest.put("package_revision","a0d77b63309af6939cb0a8799471e543fa328ac8");
        manifest.put("input_sha256",source.sha256());manifest.put("cells",n);manifest.put("scored",scored);
        manifest.put("profile",profile);manifest.put("graph",method);manifest.put("seed",seed);
        manifest.put("eligible",eligible);manifest.put("article_eligible",article);
        manifest.put("trials",Math.min(trials,eligible));manifest.put("requested_trials",trials);
        warnings.add("Roots were optimized on the observed Braak stages. This maximum is not held-out performance. Keep cell IDs private.");
        warnings.add("Profile "+profile+" used "+Math.min(eligible,trials)+" of "+eligible+" eligible roots. "+
                (n-scored)+" cells lacked a scored stage. Verify the microglia subset and UMAP orientation.");
        if (trials!=defaultCount) warnings.add("Custom trial cap differs from the profile default "+defaultCount+".");
        if (method.equals("reuse")) warnings.add("Reused one fixed-seed graph across roots. Use --graph refit to rerun fitting per trial.");
        if (selection.ties>1) warnings.add("The maximum was tied across "+selection.ties+" trials. Kept the first maximum.");
    }

    record Selection(int trial,int index,String root,double score,int ties) {}

    static Selection select(Path dir,int n,int expected) throws IOException {
        int count=0,ties=0;
        var ids=new HashSet<String>();
        var rows=new HashSet<Integer>();
        Selection best=null;
        try (var trials=open(dir.resolve("trials.tsv"),"trial","row_index","root","pearson_r")) {
            for (var row:trials) {
                int index=Integer.parseInt(field(row,"row_index"));
                double r=number(field(row,"pearson_r"),"Pearson correlation");
                String root=field(row,"root");
                if (positive(field(row,"trial"),"trial")!=++count || index<0 || index>=n || !rows.add(index) ||
                        !ids.add(root) || Math.abs(r)>1) throw new IOException("Check trial order, roots and correlations");
                if (best==null || r>best.score) {
                    best=new Selection(count,index,root,r,1);
                    ties=1;
                } else if (r==best.score) ties++;
            }
        }
        if (count!=expected || best==null) throw new IOException("Unexpected trial count");
        return new Selection(best.trial,best.index,best.root,best.score,ties);
    }

    static void checkTimes(Path dir,int n,int scored,Selection selected) throws IOException {
        int count=0,used=0;
        try (var data=open(dir.resolve("pseudotime.tsv"),"cell","pseudotime","scored")) {
            for (var row:data) {
                String cell=field(row,"cell");
                double value=number(field(row,"pseudotime"),"pseudotime");
                String flag=field(row,"scored");
                if ((count==selected.index && !cell.equals(selected.root)) || value<0 ||
                        !flag.equals("True") && !flag.equals("False")) throw new IOException("Check pseudotime output");
                count++;
                if (flag.equals("True")) used++;
            }
        }
        if (count!=n || used!=scored) throw new IOException("Pseudotime output lost cells");
    }

    private static final String WORKER="""
        import sys
        import importlib.metadata as meta
        from pathlib import Path

        def skip(message):
            Path("missing.txt").write_text(message,encoding="utf-8")
            raise SystemExit(3)

        def check(valid,message):
            if not valid: raise ValueError(message)

        for package,version in {"numpy":"1.26.4","scipy":"1.13.1","networkx":"3.3","scikit-learn":"1.5.2",
                                "pandas":"2.2.3","anndata":"0.10.8","statsmodels":"0.14.4"}.items():
            try:
                if meta.version(package)!=version:
                    skip("Install "+package+" "+version+" from the py-monocle requirements")
            except meta.PackageNotFoundError:
                skip("Missing "+package+". See py-monocle.md")
        try:
            import numpy as np
            import pandas as pd
            from scipy.stats import pearsonr
            import anndata as ad
            from py_monocle import learn_graph,order_cells
            from py_monocle._utils import create_projected_graph
        except (ImportError,OSError) as exc:
            skip("Check the isolated py-monocle runtime. "+str(exc))

        file,profile,method,seed,trials=sys.argv[1:]
        a=ad.read_h5ad(file,backed="r")
        try:
            obs=a.obs.copy()
            check("X_umap" in a.obsm,"Supply prepared X_umap coordinates")
            x=np.asarray(a.obsm["X_umap"])
        finally:
            a.file.close()
        n=len(obs)
        check(n>25 and x.shape==(n,2) and x.dtype.kind=="f" and np.isfinite(x).all(),
              "Provide at least 26 cells with two finite floating point UMAP coordinates")
        check(obs.index.is_unique and all(isinstance(k,str) and k.strip() and not any(c in k for c in '\\t\\n\\r') for k in obs.index),
              "Use unique nonblank cell IDs without tabs or newlines")
        def column(name):
            check(name in obs and pd.api.types.is_numeric_dtype(obs[name]),"Supply numeric obs."+name)
            v=obs[name].to_numpy(dtype=np.float64,na_value=np.nan)
            check(not np.isinf(v).any(),"Infinite values in obs."+name)
            return v
        braak=column("Braak")
        scored=braak>-1
        check(scored.sum()>1 and np.ptp(braak[scored])>0,"Use at least two distinct observed Braak stages")
        check(np.isin(braak[scored],np.arange(7)).all(),"Expected Braak stages 0 through 6 or missing")
        ok=(braak==0)&(column("CERAD")==1)&(column("dementia")==0)&(column("MCI")==0)
        paper_count=int(ok.sum())
        if profile=="notebook":
            ok &= (column("age")<=70)&(x[:,0]>19)&(x[:,1]>1)
        candidates=np.flatnonzero(ok)
        check(len(candidates)>0,"No eligible starting cells. Check metadata and profile-specific UMAP filters")
        trials=int(trials)
        roots=np.random.RandomState(int(seed)).choice(candidates,trials,replace=False) if len(candidates)>trials else candidates
        best=-np.inf
        winner=None
        graph=None
        rows=[]
        for j,start in enumerate(roots):
            if method=="refit" or graph is None:
                proj,mst,centers=learn_graph(matrix=x,clusters=None)
                if method=="reuse":
                    graph=create_projected_graph(x,proj,centers,mst)
            if method=="reuse":
                pt=order_cells(x,centers,projected_graph=graph,root_cells=start)
            else:
                pt=order_cells(x,centers,mst=mst,projected_points=proj,root_cells=start)
            check(len(pt)==n and np.isfinite(pt).all(),"Nonfinite pseudotime. Check graph connectivity")
            corr=float(pearsonr(pt[scored],braak[scored])[0])
            check(np.isfinite(corr),"Undefined correlation. Check pseudotime and stages")
            if corr>best:
                best=corr
                winner=pt.copy()
                chosen=j+1
            rows.append((j+1,start,obs.index[start],corr))
            print("Completed trial",j+1,"of",len(roots),flush=True)
        pd.DataFrame(rows,columns=["trial","row_index","root","pearson_r"]).to_csv(
            "trials.tsv",index=False,sep="\\t",lineterminator="\\n")
        pd.DataFrame({"cell":obs.index,"pseudotime":winner,"scored":scored}).to_csv(
            "pseudotime.tsv",index=False,sep="\\t",lineterminator="\\n")
        Path("summary.txt").write_text("\\n".join(map(str,[n,int(scored.sum()),paper_count,len(candidates),chosen])),encoding="ascii")
        """;
}
