/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class TissueOriginal {
    static final String HELP = """
        tissue original --observed TSV --predicted TSV --calibration-genes LIST --out NEW
          (--coordinates TSV | --graph TSV) [--release p009|1.0.1 --weight exp_cos|uniform|spatial_connectivities
           --graph-method fixed_radius|fixed|delaunay|radius|delaunay_radius --neighbors 15 --radius R
           --grouping kmeans_gene_cell|none --k 4 --k2 2 --n-pc N --n-pc2 N --groups TSV
           --weight-n-pc 10 (1.0.1) --mean-normalized false (p009) --add-one true --alpha .33 --symmetric true
           --conditions TSV --group1 LABEL --group2 LABEL --n-imputations 100 --mi-symmetric false --seed 0
           --python EXEC --source DIR --cores 1 --timeout-seconds 86400]
          Inputs have cell_id and gene columns. Coordinates use cell_id,x,y. A directed graph uses
          cell_id,neighbor,weight and includes a positive diagonal. Conditions use cell_id,condition.
          Supply held-out predictions for calibration genes and matched measured expression.
          See variability.tsv, scores.tsv, residuals.tsv, groups.tsv, lower.tsv, upper.tsv and WARNINGS.md.
        """;
    private static final Path PREFIX=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","tissue");
    private static final Set<String> OPTIONS=Set.of("observed","predicted","calibration-genes","coordinates","graph","release",
        "weight","graph-method","neighbors","radius","grouping","k","k2","n-pc","n-pc2","groups","weight-n-pc","mean-normalized",
        "add-one","alpha","symmetric","conditions","group1","group2","n-imputations","mi-symmetric","seed","python","source","cores","timeout-seconds","out");
    private TissueOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            if(!op.equals("original"))throw new IllegalArgumentException("Use tissue original");
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("TISSUE",op,o,out,err,(work,manifest,warnings)->analyze(o,work,manifest,warnings));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See tissue original --help.");return 2;}
    }

    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        if(o.containsKey("graph")==o.containsKey("coordinates"))throw new IOException("Provide exactly one of --coordinates or --graph");
        String release=o.getOrDefault("release","p009");
        if(!Set.of("p009","1.0.1").contains(release))throw new IOException("Use --release p009 or 1.0.1");
        if(o.containsKey("weight-n-pc") && release.equals("p009"))throw new IOException("--weight-n-pc is supported with --release 1.0.1");
        if(o.containsKey("mean-normalized") && release.equals("1.0.1"))throw new IOException("--mean-normalized is supported with --release p009");
        if(o.containsKey("conditions")!=o.containsKey("group1") || o.containsKey("conditions")!=o.containsKey("group2"))
            throw new IOException("For the multiple-imputation t-test supply --conditions, --group1 and --group2 together");
        if(o.containsKey("graph") && (o.containsKey("neighbors")||o.containsKey("graph-method")||o.containsKey("radius")))
            throw new IOException("Graph construction options require --coordinates");
        int cores=FollowupSupport.integer(o,"cores",1,1,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path runtime=PREFIX.resolve("runtime/bin/python");
        String python=o.getOrDefault("python",Files.isExecutable(runtime)?runtime.toString():"python3");
        if(o.containsKey("python")) {
            Path chosen=Path.of(python).toAbsolutePath().normalize();
            if(!Files.isRegularFile(chosen)||!Files.isExecutable(chosen))throw new VariantScoreAnalysis.Unavailable("Install the TISSUE Python environment and set --python to its executable");
            python=chosen.toString();
        }
        Path script=work.resolve("run.py");
        var cmd=new ArrayList<>(List.of(python,script.toString(),"--release",release));
        for(String name:List.of("observed","predicted","calibration-genes","coordinates","graph","groups","conditions")) {
            if(!o.containsKey(name) && !List.of("observed","predicted","calibration-genes").contains(name))continue;
            Path f=Path.of(FollowupSupport.required(o,name)).toAbsolutePath().normalize();
            if(!Files.isRegularFile(f))throw new NoSuchFileException("Restore the --"+name+" file or correct its path");
            if(Files.size(f)==0)throw new IOException("--"+name+" is empty. Supply the documented table or gene list");
            cmd.add("--"+name);cmd.add(f.toRealPath().toString());manifest.put(name+"_sha256",FollowupSupport.hash(f));
        }
        Path source=Path.of(o.getOrDefault("source",PREFIX.resolve(release).toString())).toAbsolutePath().normalize();
        if(!Files.isRegularFile(source.resolve("tissue/main.py")))throw new VariantScoreAnalysis.Unavailable("Restore the pinned original tissue/main.py and downstream.py and set --source to their package root");
        cmd.add("--source");cmd.add(source.toRealPath().toString());
        for(String name:List.of("weight","graph-method","neighbors","radius","grouping","k","k2","n-pc","n-pc2",
                "weight-n-pc","mean-normalized","add-one","alpha","symmetric","group1","group2","n-imputations","mi-symmetric","seed"))
            if(o.containsKey(name)){cmd.add("--"+name);cmd.add(o.get(name));manifest.put(name,o.get(name));}
        manifest.put("release",release);manifest.put("cores",cores);
        try(var in=TissueOriginal.class.getResourceAsStream("/org/jlinalg/tissue/run.py")) {
            if(in==null)throw new IOException("Restore the complete OmicsMatic JAR with the TISSUE worker");
            Files.copy(in,script);
        }
        var pb=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(work.getParent().resolve("caller.log").toFile());
        for(String key:List.of("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMBA_NUM_THREADS"))pb.environment().put(key,Integer.toString(cores));
        pb.environment().put("MPLBACKEND","Agg");pb.environment().put("PYTHONDONTWRITEBYTECODE","1");
        Process child;
        try {child=pb.start();}catch(IOException ex){throw new VariantScoreAnalysis.Unavailable("Install a working CPU Python runtime with Squidpy, Scanpy and TISSUE, and set --python");}
        try {
            if(!child.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("TISSUE exceeded --timeout-seconds. Inspect caller.log and increase the limit or reduce the cohort");
        } finally {
            if(child.isAlive()) {
                var tree=OwnedProcesses.descendants(child).toList();tree.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();for(var node:tree)if(node.isAlive())node.onExit().get(10,TimeUnit.SECONDS);
            }
            Files.deleteIfExists(script);
        }
        if(child.exitValue()!=0) {
            var file=work.resolve("diagnosis.txt");
            String msg=Files.isRegularFile(file)?Files.readString(file).strip():"Original TISSUE failed. Inspect caller.log and verify graph coverage, group sizes and available memory";
            if(child.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(msg);
            throw new IOException(msg);
        }
        var expected=new ArrayList<>(List.of("graph.tsv","variability.tsv","scores.tsv","residuals.tsv","groups.tsv","lower.tsv","upper.tsv","runtime.tsv"));
        if(o.containsKey("conditions"))expected.add("mi.tsv");
        for(String f:expected)if(!Files.isRegularFile(work.resolve(f))||Files.size(work.resolve(f))==0)throw new IOException("Original result missing "+f+". Inspect caller.log");
        for(String notice:Files.readAllLines(work.resolve("warnings.txt")))if(!notice.isBlank())warnings.add("WARNING. "+notice);
        Files.delete(work.resolve("warnings.txt"));
    }
}
