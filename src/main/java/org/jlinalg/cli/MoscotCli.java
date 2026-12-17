/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R020. Temporal transport on prepared coordinates, with explicit marginal semantics. */
final class MoscotCli {
    private MoscotCli() {}
    private static final String REV="b1316bc47d52dcd14007f1ea718f8997fbb3f257";
    private static final String TREE="2bf5e3307df8701c5d1de2724bcedc310ec75ef0b6e07036b437f4b4b584d373";
    private static final int[] AGES={15,30,60,90,120,150,450};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    moscot temporal --input FILE.h5ad --python FILE --source DIR --out NEW
                        --marginals script|formula --scores human|provided
                        [--iterations 25000] [--pretrain-iterations 15001] [--batch-size 1024]
                        [--valid-freq 250] [--log-freq 10] [--patience 100] [--timeout-seconds 86400]
                    Use pinned src/moscot at b1316bc47d and docs/literature/moscot/requirements.txt.
                    Supply X_scpoli and integer organoid_age_days across all seven groups.
                    Human rescoring uses expression. Provided needs numeric prolif and apoptosis.
                    Script uses upstream default marginals. Formula binds normalized exp(4*(prolif-apoptosis)).
                    Reports reverse transport displacements, including the terminal age group.
                    SKIP3 missing requirements. FAIL2 invalid analysis. See docs/literature/moscot.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("temporal")) throw new IOException("Select temporal");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","python","source","out","marginals","scores","iterations",
                           "pretrain-iterations","batch-size","valid-freq","log-freq","patience","timeout-seconds"));
            return VariantScoreAnalysis.execute("moscot","temporal",opt,out,err,(dir,m,w)->execute(opt,dir,m,w));
        } catch(Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See moscot --help.");
            return 2;
        }
    }

    static int bin(int age) throws IOException {
        if (age>0) for (int end:AGES) if (age<=end) return end;
        throw new IOException("Use integer ages in 1..450");
    }

    static double weight(double prolif,double apoptosis) throws IOException {
        double value=Math.exp(4*(prolif-apoptosis));
        if (!Double.isFinite(value) || value<=0) throw new IOException("Invalid mass. Check score scales");
        return value;
    }

    static void copyPackage(Path pkg,Path copy) throws Exception {
        if (!Files.isDirectory(pkg)) throw new VariantScoreAnalysis.Unavailable(
                "Supply --source pointing to src/moscot at "+REV);
        if (Files.isSymbolicLink(pkg)) throw new IOException("Use an unlinked moscot source tree");
        List<String> files=new ArrayList<>();
        try (var walk=Files.walk(pkg)) {
            for (var it=walk.iterator();it.hasNext();) {
                Path file=it.next();
                if (Files.isSymbolicLink(file)) throw new IOException("Use unlinked source files");
                if (!Files.isRegularFile(file)) continue;
                String rel=pkg.relativize(file).toString().replace('\\','/');
                if (!rel.endsWith(".py") && !rel.endsWith(".txt") && !rel.equals("py.typed")) continue;
                Path dest=copy.resolve(rel);
                Files.createDirectories(dest.getParent());
                Files.copy(file,dest);
                files.add(FollowupSupport.hash(dest)+"\t"+rel+"\n");
            }
        }
        Collections.sort(files);
        String hash=HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256")
                .digest(String.join("",files).getBytes(StandardCharsets.UTF_8)));
        if (files.size()!=65 || !TREE.equals(hash))
            throw new IOException("Unexpected moscot source digest "+hash+". Use the unmodified archive at "+REV);
    }

    static int checkCells(Path file) throws IOException {
        Set<String> ids=new HashSet<>();
        Set<Integer> bins=new HashSet<>();
        try (var rows=open(file,"cell","day","bin","prolif","apoptosis","weight","fraction")) {
            for (var r:rows) {
                if (!ids.add(field(r,"cell"))) throw new IOException("Duplicate cell");
                int end=bin(positive(field(r,"day"),"day"));
                bins.add(end);
                if (end!=positive(field(r,"bin"),"bin")) throw new IOException("Inconsistent age bin");
                double expected=weight(number(field(r,"prolif"),"prolif"),number(field(r,"apoptosis"),"apoptosis"));
                double fraction=number(field(r,"fraction"),"fraction");
                if (!(fraction>0 && fraction<=1+1e-12) || Math.abs(number(field(r,"weight"),"weight")/expected-1)>1e-10)
                    throw new IOException("Inconsistent cell weight");
            }
        }
        if (bins.size()!=AGES.length) throw new IOException("Populate all seven age bins");
        return ids.size();
    }

    private static Path path(Map<String,String> opt,String name) {
        return Path.of(FollowupSupport.required(opt,name)).toAbsolutePath().normalize();
    }
    private static void execute(Map<String,String> opt,Path dir,Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String mode=FollowupSupport.required(opt,"marginals"),scores=FollowupSupport.required(opt,"scores");
        if (!Set.of("script","formula").contains(mode)) throw new IOException("Select script or formula");
        if (!Set.of("human","provided").contains(scores)) throw new IOException("Select human or provided");
        var settings=new LinkedHashMap<String,Integer>();
        settings.put("iterations",25000);
        settings.put("pretrain-iterations",15001);
        settings.put("batch-size",1024);
        settings.put("valid-freq",250);
        settings.put("log-freq",10);
        settings.put("patience",100);
        settings.replaceAll((key,value)->FollowupSupport.integer(opt,key,value,1,10000000));
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",86400,1,604800);
        var source=input(opt,"input");
        Path python=path(opt,"python"),pkg=path(opt,"source");
        if (!Files.isRegularFile(python) || !Files.isExecutable(python))
            throw new VariantScoreAnalysis.Unavailable("Supply an isolated Python executable. See moscot.md");
        Path verified=Files.createDirectory(dir.resolve("moscot"));
        copyPackage(pkg,verified);
        Path runner=dir.resolve("worker.py");
        Files.writeString(runner,WORKER);
        List<String> cmd=new ArrayList<>(List.of(python.toString(),"-s","-B","-X","utf8",
                runner.toAbsolutePath().toString(),source.path().toString(),mode,scores));
        for (int v:settings.values()) cmd.add(Integer.toString(v));
        var builder=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve("temporal.log").toFile());
        var env=builder.environment();
        env.put("JAX_PLATFORMS","cpu");env.put("FLAX_RETURN_FROZENDICT","true");
        env.put("JAX_ENABLE_X64","0");env.put("XLA_PYTHON_CLIENT_PREALLOCATE","false");
        env.remove("PYTHONPATH");env.remove("PYTHONHOME");
        env.put("PYTHONHASHSEED","0");env.put("CUDA_VISIBLE_DEVICES","");
        for (String k:List.of("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMBA_NUM_THREADS"))
            env.put(k,"1");
        var process=builder.start();
        try {
            if (!process.waitFor(timeout,java.util.concurrent.TimeUnit.SECONDS))
                throw new IOException("moscot timed out. Check available memory and --timeout-seconds");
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
            try (var lines=Files.lines(dir.resolve("temporal.log"))) {
                last=lines.filter(s->!s.isBlank()).reduce((a,b)->b).orElse("no program diagnostic");
            }
            throw new IOException("moscot exited "+process.exitValue()+". "+last.substring(0,Math.min(last.length(),800)));
        }
        source.check();
        Files.delete(runner);
        FollowupSupport.removeTree(verified);

        manifest.put("cells",checkCells(dir.resolve("cells.tsv")));
        manifest.put("source_revision",REV);
        manifest.put("source_tree_sha256",TREE);
        manifest.put("input_sha256",source.sha256());
        manifest.put("marginals",mode);
        manifest.put("scores",scores);
        manifest.put("training_parameters",settings);
        manifest.put("adjacent_maps",6);
        warnings.add("Check temporal.log for omitted genes and training warnings. Review training.tsv before interpretation.");
        warnings.add("Reverse pull on each source group and the last target follows the study script. These displacements do not establish cell fates.");
        warnings.add(mode.equals("script")?"Script stores the formula but passes default marginals. Inspect masses.tsv."
                :"Formula explicitly binds per-group normalized weights on both sides. This differs from the authors' script.");
        if(settings.get("iterations")<25000 || settings.get("pretrain-iterations")<15001)
            warnings.add("Reduced training budget. Check stability before interpreting any values.");
    }
    private static final String WORKER="""
        import sys
        from pathlib import Path
        import importlib.metadata as meta

        def skip(message):
            Path("missing.txt").write_text(message,encoding="utf-8")
            raise SystemExit(3)
        def check(ok,msg):
            if not ok: raise ValueError(msg)

        for key,pin in {"numpy":"1.26.2","scipy":"1.11.4","pandas":"1.5.3","jax":"0.4.20","jaxlib":"0.4.20",
                        "anndata":"0.9.2","flax":"0.7.5","optax":"0.1.7","ott-jax":"0.4.0","scanpy":"1.9.6"}.items():
            try: v=meta.version(key)
            except meta.PackageNotFoundError: skip("Install "+key+" from the moscot requirements in an isolated environment")
            if v!=pin: skip("Expected "+key+" "+pin+" in the moscot environment. Found "+v)
        try:
            import numpy as np, pandas as pd, anndata as ad, jax, jax.numpy as jnp
            from moscot.problems.time import TemporalNeuralProblem
        except (ImportError,OSError) as exc:
            skip("Check the isolated moscot installation. "+str(exc))
        file,mode,scores=sys.argv[1:4]
        iterations,pretrain,batch,valid,log,patience=map(int,sys.argv[4:])
        data=ad.read_h5ad(file)
        check(data.obs_names.is_unique and all(isinstance(v,str) and v.strip() and not any(c in v for c in '\\t\\r\\n') for v in data.obs_names),
              "Supply unique nonblank cell IDs without tabs or line breaks")
        check("organoid_age_days" in data.obs,"Supply obs.organoid_age_days")
        ages=pd.to_numeric(data.obs.organoid_age_days,errors="raise")
        check(np.isfinite(ages).all() and ages.between(1,450).all() and (ages==np.floor(ages)).all(),
              "Use complete integer ages from 1 through 450. Subset missing or out-of-range rows explicitly")
        bins=[15,30,60,90,120,150,450]
        binned=pd.to_numeric(pd.cut(ages.astype(int),bins=[0]+bins,labels=bins))
        data.obs["binned_ages"]=binned
        check(set(binned)==set(bins),"All seven bins must be populated")
        check("X_scpoli" in data.obsm,"Supply obsm.X_scpoli")
        x=np.asarray(data.obsm["X_scpoli"])
        check(x.ndim==2 and x.shape[1]>0 and x.dtype.kind=="f" and np.isfinite(x).all(),
              "Supply finite floating point scPoli coordinates")
        model=TemporalNeuralProblem(data)
        if scores=="human":
            check(data.var_names.is_unique and (data.raw is None or data.raw.var_names.is_unique),
                  "Use unique gene names before marginal scoring")
            model=model.score_genes_for_marginals(gene_set_proliferation="human",gene_set_apoptosis="human",
                                                   proliferation_key="prolif")
        else:
            for col in ("prolif","apoptosis"):
                check(col in data.obs,"Provide numeric obs."+col)
                data.obs[col]=pd.to_numeric(data.obs[col],errors="raise")
            model.proliferation_key="prolif"
            model.apoptosis_key="apoptosis"
        obs=data.obs
        for col in ("prolif","apoptosis"):
            obs[col]=obs[col].astype("float64")
            check(np.isfinite(obs[col]).all(),"Check "+col+" values")
        weight=np.exp(4*(obs.prolif-obs.apoptosis))
        check(np.isfinite(weight).all() and (weight>0).all(),"Nonpositive or nonfinite formula weight. Check score scales")
        obs["marginals"]=weight
        obs["fraction"]=weight/weight.groupby(binned).transform("sum")
        check((obs.fraction>0).all(),"Underflow in per-bin mass. Check score scales")
        options={} if mode=="script" else dict(a="fraction",b="fraction")
        model=model.prepare(time_key="binned_ages",joint_attr="X_scpoli",**options)
        pairs=list(zip(bins,bins[1:]))
        check(set(model)==set(pairs),"Unexpected temporal pairs")
        summary=[]
        def side_mass(s,t,group,role,masses):
            mask=(binned==group).values
            v=np.asarray(masses).ravel()
            check(v.shape==(int(mask.sum()),) and np.isfinite(v).all() and (v>=0).all() and v.sum()>0,
                  "Invalid "+role+" marginal for "+str(group)+". Check score ranges and age gaps")
            return pd.DataFrame(dict(source=s,target=t,side=role,cell=data.obs_names[mask],mass=v))
        for s,t in pairs:
            sub=model[(s,t)]
            check(np.isclose(np.sum(sub.a),1) and np.isclose(np.sum(sub.b),1),"Unexpected marginal totals")
            summary.append(side_mass(s,t,s,"source",sub.a))
            summary.append(side_mass(s,t,t,"target",sub.b))
        pd.concat(summary).to_csv("masses.tsv",sep="\\t",index=False,lineterminator="\\n")
        model=model.solve(iterations=iterations,compute_wasserstein_baseline=False,batch_size=batch,
                          valid_freq=valid,log_freq=log,patience=patience,pretrain=True,train_size=1,
                          pretrain_iters=pretrain)

        from moscot.backends.ott.output import NeuralOutput
        logs=[]
        dx=np.empty_like(x,dtype=np.float32)
        for s,t in pairs:
            sol=model[(s,t)].solution
            check(isinstance(sol,NeuralOutput),"Expected neural transport output. Check the moscot source revision")
            check(len(sol.training_logs["train_logs"]["loss"])>0,"Missing neural training diagnostics")
            for phase,metrics in sol.training_logs.items():
                for key,values in metrics.items():
                    for i,value in enumerate(np.atleast_1d(values)):
                        check(np.isfinite(float(value)),"Nonfinite training statistic "+key)
                        logs.append((s,t,phase,key,i,float(value)))
            for group in ([s,t] if t==450 else [s]):
                mask=(binned==group).values
                z=jnp.array(x[mask].copy())
                result=np.asarray(sol.pull(z)-z)
                check(result.shape==z.shape and np.isfinite(result).all(),"Invalid neural displacement")
                dx[mask]=result
        def write(table,name):
            table.to_csv(name+".tsv",sep="\\t",lineterminator="\\n",index=False)
        write(pd.DataFrame(logs,columns=["source","target","phase","metric","index","value"]),"training")
        write(pd.DataFrame(dict(cell=data.obs_names,day=ages.astype(int),bin=binned,prolif=obs.prolif,
                                apoptosis=obs.apoptosis,weight=weight,fraction=obs.fraction)),"cells")
        table=pd.DataFrame(dx,columns=["delta_"+str(j+1) for j in range(dx.shape[1])])
        table.insert(0,"cell",data.obs_names)
        write(table,"displacements")
        """;
}
