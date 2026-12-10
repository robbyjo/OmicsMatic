/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Original Python MAGIC 3.0.0, including labeled output and the fitted graph. */
final class MagicOriginalCli {
    static final String HELP = """
            magic impute-original (--expression FILE.tsv | --h5ad FILE [--layer NAME]) --out NEW
              [--genes FILE] [--knn 5] [--knn-max N] [--decay 1|none] [--t 3|auto]
              [--n-pca 100|none] [--solver exact|approximate] [--seed 0] [--export-graph true|false]
              [--version 3.0.0] [--python PATH] [--timeout-seconds 14400]
            Input TSV begins with cell, then one column per gene. Cell and gene names must be unique.
            H5AD uses X or a named layer. Supply already processed values. --genes names one gene per line.
            imputed.tsv preserves the cell and source gene order. Optional graph.tsv records affinity and transition.
            Read settings.tsv, original.log and WARNINGS.md. See docs/literature/magic/ORIGINAL.md.
            """;
    private static final String SETUP = "Install magic-impute==3.0.0 with tools/literature/magic/runtime_install.py "
            + "or pass --python pointing to its environment. See docs/literature/magic/ORIGINAL.md.";
    private static final Set<String> OPTIONS = Set.of("expression","h5ad","layer","genes","knn","knn-max","decay",
            "t","n-pca","solver","seed","export-graph","version","python","out","timeout-seconds");

    private MagicOriginalCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("--help","help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("magic","impute-original",opts,out,err,
                    (work, manifest, warnings) -> execute(opts,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See magic impute-original --help.");
            return 2;
        }
    }
    private static Path file(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new IOException("Missing --"+key+" file "+path);
        return path;
    }
    private static String positiveOr(Map<String,String> opts,String key,int value,String alternative) {
        if (alternative.equals(opts.get(key))) return alternative;
        return Integer.toString(FollowupSupport.integer(opts,key,value,1,Integer.MAX_VALUE));
    }
    private static void execute(Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        if (!"3.0.0".equals(opts.getOrDefault("version","3.0.0"))) throw new IOException("Select --version 3.0.0");
        boolean h5ad=opts.containsKey("h5ad");
        if (h5ad==opts.containsKey("expression")) throw new IOException("Supply exactly one of --expression or --h5ad");
        if (!h5ad && opts.containsKey("layer")) throw new IOException("--layer requires --h5ad");
        String solver=opts.getOrDefault("solver","exact");
        if (!Set.of("exact","approximate").contains(solver)) throw new IOException("Choose --solver exact or approximate");
        int knn=FollowupSupport.integer(opts,"knn",5,1,Integer.MAX_VALUE);
        String max=opts.containsKey("knn-max") ? Integer.toString(FollowupSupport.integer(opts,"knn-max",1,1,Integer.MAX_VALUE)) : "none";
        String decay=opts.getOrDefault("decay","1");
        if (!decay.equals("none") && FollowupSupport.number(opts,"decay",1)<=0) throw new IOException("--decay must be positive or none");
        String t=positiveOr(opts,"t",3,"auto"), pca=positiveOr(opts,"n-pca",100,"none");
        int seed=FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",14400,1,604800);
        boolean graph=FollowupSupport.bool(opts,"export-graph",false);
        Path data=file(opts,h5ad ? "h5ad" : "expression"), genes=opts.containsKey("genes") ? file(opts,"genes") : null;
        manifest.put("package","magic-impute==3.0.0");
        manifest.put("input_sha256",FollowupSupport.hash(data));
        if (genes!=null) manifest.put("genes_sha256",FollowupSupport.hash(genes));
        String py=FollowupSupport.executable(opts.getOrDefault("python",System.getenv().getOrDefault("MAGIC_PYTHON","python3")));
        Path stage=Files.createTempDirectory(work,".magic-");
        try {
            Path script=stage.resolve("original.py");
            try(var in=MagicOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/magic/original.py")) {
                if (in==null) throw new IOException("Missing packaged MAGIC resource original.py. Restore the application JAR");
                Files.copy(in,script);
            }
            var cmd=List.of(py,"-I",script.toString(),h5ad ? "h5ad" : "tsv",data.toString(),
                    opts.getOrDefault("layer",""),genes==null ? "" : genes.toString(),Integer.toString(knn),max,
                    decay,t,pca,solver,Integer.toString(seed),Boolean.toString(graph),work.toAbsolutePath().toString());
            var builder=new ProcessBuilder(cmd).directory(stage.toFile()).redirectErrorStream(true)
                    .redirectOutput(work.getParent().resolve("original.log").toFile());
            for (String v : List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"))
                builder.environment().put(v,"1");
            builder.environment().put("MPLCONFIGDIR",stage.resolve("mpl").toString());
            builder.environment().put("NUMBA_CACHE_DIR",stage.resolve("numba").toString());
            Process process;
            try { process=builder.start(); }
            catch(IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot start Python. "+SETUP); }
            try {
                process.getOutputStream().close();
                if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("MAGIC timed out. Check original.log or raise --timeout-seconds");
            } finally {
                if (process.isAlive()) {
                    OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                }
            }
            if (process.exitValue()!=0) {
                String detail;
                try(var lines=Files.lines(work.getParent().resolve("original.log"))) {
                    detail=lines.filter(s->!s.isBlank()).reduce((a,b)->b).orElse("Python exited without a diagnostic");
                }
                if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail+". "+SETUP);
                throw new IOException(detail+". Inspect original.log, matrix labels and parameters");
            }
            var outputs=new ArrayList<>(List.of("imputed.tsv","settings.tsv"));
            if (graph) outputs.add("graph.tsv");
            for (String name : outputs) {
                Path path=work.resolve(name);
                if (!Files.isRegularFile(path) || Files.size(path)==0) throw new IOException("Original MAGIC omitted "+name);
            }
            if (Files.isRegularFile(work.resolve("source-warnings.txt"))) warnings.addAll(Files.readAllLines(work.resolve("source-warnings.txt")));
        } finally { FollowupSupport.removeTree(stage); }
    }
}
