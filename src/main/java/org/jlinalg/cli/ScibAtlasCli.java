/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R046 names scIB 1.1.4. The distinct scib_metrics notebook has a separate command. */
final class ScibAtlasCli {
    private ScibAtlasCli() {}

    private static final String HELP = """
            scib benchmark --python EXE --pre RAW.h5ad --post INTEGRATED.h5ad --embedding KEY --out NEW
              [--batch donorID_unified] [--label level_3_annot] [--timeout 7200]
              Original scib 1.1.4 metrics_fast on aligned, preprocessed AnnData objects.
              Supply the post-integration neighbor graph and embedding, not a UMAP plot.
              See docs/omics-integration.md for versions and the separate scib-metrics notebook.
              SKIP3. Restore files or install the pinned packages in the specified environment.
              FAIL2. Check cell and feature alignment, metadata, graph, values and execution.
            """;

    private static final String SCRIPT = """
            import sys, importlib.metadata as md
            try:
                if md.version("scib") != "1.1.4":
                    print("Expected scib 1.1.4, found",md.version("scib"),file=sys.stderr)
                    sys.exit(3)
                import scib, anndata, numpy as np, scipy.sparse as sp
            except (ImportError, OSError, md.PackageNotFoundError) as e:
                print("Install scib 1.1.4 with compatible scanpy, anndata and pandas<2:",e,file=sys.stderr)
                sys.exit(3)
            def check(ok, message):
                if not ok: raise ValueError(message)
            pre,post,rep,batch,label = sys.argv[1:]
            a=anndata.read_h5ad(pre)
            b=anndata.read_h5ad(post)
            check(a.obs_names.is_unique and a.obs_names.equals(b.obs_names),"Match unique cell IDs in order")
            check(a.var_names.is_unique and a.var_names.equals(b.var_names),"Match unique features in order")
            check(batch!=label,"Supply distinct batch and cell-type labels")
            for col in (batch,label):
                x=a.obs[col]
                y=b.obs[col]
                check(not x.isna().any() and not y.isna().any(),"Missing labels in "+col)
                check(1<x.nunique()<len(x) and np.array_equal(x.to_numpy(),y.to_numpy()),"Check grouping and alignment for "+col)
                for ad in (a,b):
                    ad.obs[col]=ad.obs[col].astype("category").cat.remove_unused_categories()
            def finite(x):
                return np.isfinite(x.data if sp.issparse(x) else x).all()
            check(a.X is not None and b.X is not None and finite(a.X) and finite(b.X),"Supply finite expression matrices")
            check(rep in b.obsm and finite(b.obsm[rep]),"Missing or nonfinite integration embedding")
            check("neighbors" in b.uns and "connectivities" in b.obsp,"Supply an integrated neighborhood graph")
            graph=b.obsp["connectivities"]
            check(sp.issparse(graph) and graph.nnz>0 and finite(graph) and np.min(graph.data)>=0,"Invalid sparse connectivity graph")
            provenance=b.uns["neighbors"].get("params",{}).get("use_rep")
            if provenance is not None: check(provenance==rep,"Graph was built on a different representation")
            else: print("WARNING: graph use_rep unavailable. Verify graph provenance.",file=sys.stderr)
            np.random.seed(0)
            scores=scib.metrics.metrics_fast(a,b,batch_key=batch,label_key=label,embed=rep,organism="human",verbose=False)
            keys=["ASW_label","ASW_label/batch","PCR_batch","isolated_label_silhouette","graph_conn","hvg_overlap"]
            scores.loc[keys].to_csv("metrics.tsv",sep="\\t",index_label="metric",header=["value"],na_rep="NaN")
            with open("versions.tsv","w",encoding="utf8") as f:
                print("package","version",sep="\\t",file=f)
                for p in ("scib","scanpy","anndata","numpy","pandas","scipy","scikit-learn"):
                    print(p,md.version(p),sep="\\t",file=f)
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("benchmark")) throw new IllegalArgumentException("Use scib benchmark");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("pre","post","python","embedding","batch","label","timeout","out"));
            return VariantScoreAnalysis.execute("scib","benchmark",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scib --help.");
            return 2;
        }
    }

    static void validate(Path metrics) throws IOException {
        var remaining = new HashSet<>(List.of("ASW_label","ASW_label/batch","PCR_batch",
                "isolated_label_silhouette","graph_conn","hvg_overlap"));
        try (var t = open(metrics,"metric","value")) {
            for (var row : t) {
                String key = field(row,"metric");
                if (!remaining.remove(key)) throw new IOException("Duplicate or unknown scIB metric " + key);
                double value = number(field(row,"value"),key);
                if (value<0 || value>1) throw new IOException("Invalid scaled metric " + key);
            }
        }
        if (!remaining.isEmpty()) throw new IOException("Missing scIB results " + remaining);
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> warnings) throws Exception {
        String embed = FollowupSupport.required(opts,"embedding");
        String batch = opts.getOrDefault("batch","donorID_unified"), label = opts.getOrDefault("label","level_3_annot");
        if (batch.equals(label)) throw new IOException("Use distinct batch and cell label columns");
        Pin pre = input(opts,"pre"), post = input(opts,"post"), python = input(opts,"python");
        Path script = Files.writeString(dir.resolve("benchmark.py"),SCRIPT);
        Path log = dir.resolve("engine.log"), metrics = dir.resolve("metrics.tsv");
        int code = process(List.of(python.path().toString(),"-B",script.toAbsolutePath().toString(),
                pre.path().toString(),post.path().toString(),embed,batch,label),log,dir,
                positive(opts.getOrDefault("timeout","7200"),"timeout"));
        pre.check();
        post.check();
        python.check();
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Supply Python with scib==1.1.4 and compatible packages. " + diagnostic(log));
        if (code!=0 || !Files.isRegularFile(metrics) || !Files.isRegularFile(dir.resolve("versions.tsv")))
            throw new IOException("scIB benchmark failed. Review H5AD data and dependencies. " + diagnostic(log));
        validate(metrics);
        try (var t = open(dir.resolve("versions.tsv"),"package","version")) {
            if (t.stream().noneMatch(r -> r.get("package").equals("scib") && r.get("version").equals("1.1.4")))
                throw new IOException("Missing scIB version record");
        }
        try (var lines = Files.lines(log,java.nio.charset.StandardCharsets.ISO_8859_1)) {
            if (lines.anyMatch(s -> s.toLowerCase(Locale.ROOT).contains("warning") || s.contains("less than the specified number")))
                warnings.add("WARNING. Review scIB diagnostics in engine.log, including graph provenance and small feature panels.");
        }
        m.put("scib","1.1.4");
        m.put("pre_sha256",pre.sha256());
        m.put("post_sha256",post.sha256());
        m.put("python_sha256",python.sha256());
        m.put("embedding",embed);
        m.put("batch",batch);
        m.put("label",label);
    }
}
