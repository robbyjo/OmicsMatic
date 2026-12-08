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

/** Runs the original SpaGE predictor on aligned normalized expression tables. */
final class SpageOriginal {
    static final String HELP = """
        spage original --spatial TSV[.gz] --reference TSV[.gz] --out NEW
          [--mode predict|leave-one-out --genes LIST --n-pv 15 --release upstream|p009
           --python EXEC --source DIR --seed 0 | --rng-state MT19937.json --cores 1 --timeout-seconds 86400]
          Input matrices contain cells in rows, a leading cell_id column and gene-symbol headers.
          Supply normalized expression with consistent gene names and at least 50 reference cells.
          Genes are one per line. Predict defaults to reference-only genes. Leave-one-out defaults
          to all common genes and removes only the held-out spatial column for each original fit.
          Inspect predictions.tsv, diagnostics.tsv, run-summary.tsv and WARNINGS.md.
        """;
    private static final Path PREFIX=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","spage");
    private static final Set<String> OPTIONS=Set.of("spatial","reference","genes","out","mode","release",
        "n-pv","python","source","seed","rng-state","cores","timeout-seconds");
    private SpageOriginal() {}
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            if (!op.equals("original")) throw new IllegalArgumentException("Use spage original");
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("SpaGE",op,o,out,err,(work,manifest,warnings)->analyze(o,work,manifest,warnings));
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See spage original --help.");return 2;}
    }

    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String mode=o.getOrDefault("mode","predict"),release=o.getOrDefault("release","upstream");
        if (!Set.of("predict","leave-one-out").contains(mode)) throw new IOException("Use --mode predict or leave-one-out");
        if (!Set.of("upstream","p009").contains(release)) throw new IOException("Use --release upstream or p009");
        if (o.containsKey("seed") && o.containsKey("rng-state")) throw new IOException("Choose one of --seed and --rng-state");
        int pv=FollowupSupport.integer(o,"n-pv",15,1,Integer.MAX_VALUE);
        int seed=FollowupSupport.integer(o,"seed",0,0,Integer.MAX_VALUE);
        int cores=FollowupSupport.integer(o,"cores",1,1,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path executable=PREFIX.resolve("runtime/bin/python");
        String python=o.getOrDefault("python",Files.isExecutable(executable)?executable.toString():"python3");
        if (o.containsKey("python")) {
            Path given=Path.of(python).toAbsolutePath().normalize();
            if (!Files.isRegularFile(given)||!Files.isExecutable(given))
                throw new VariantScoreAnalysis.Unavailable("Install the SpaGE Python dependencies and select the interpreter with --python");
            python=given.toString();
        }
        var script=work.resolve("run.py");
        var cmd=new ArrayList<>(List.of(python,script.toString(),"--mode",mode,"--release",release,"--n-pv",Integer.toString(pv),"--seed",Integer.toString(seed)));
        for (String key:List.of("spatial","reference","genes","rng-state")) {
            if ((key.equals("genes") || key.equals("rng-state")) && !o.containsKey(key)) continue;
            Path file=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new NoSuchFileException("Restore --"+key+" or specify the correct file");
            if (Files.size(file)==0) throw new IOException("Empty --"+key+" file. Check the expression matrix or gene list");
            cmd.add("--"+key);cmd.add(file.toRealPath().toString());manifest.put(key+"_sha256",FollowupSupport.hash(file));
        }
        Path source=o.containsKey("source")?Path.of(o.get("source")).toAbsolutePath().normalize():PREFIX.resolve(release);
        if (!Files.isRegularFile(source.resolve("SpaGE/main.py"))) throw new VariantScoreAnalysis.Unavailable("Restore the pinned MIT checkout containing SpaGE/main.py and select its root with --source");
        cmd.add("--source");cmd.add(source.toRealPath().toString());
        manifest.put("release",release);manifest.put("mode",mode);manifest.put("n_pv",pv);manifest.put("cores",cores);
        if (!o.containsKey("rng-state")) manifest.put("seed",seed);
        try (var in=SpageOriginal.class.getResourceAsStream("/org/jlinalg/spage/run.py")) {
            if (in==null) throw new IOException("Restore the full OmicsMatic JAR with the SpaGE worker");
            Files.copy(in,script);
        }
        var builder=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(work.getParent().resolve("caller.log").toFile());
        for (String name:List.of("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS")) builder.environment().put(name,Integer.toString(cores));
        builder.environment().put("PYTHONHASHSEED",Integer.toString(seed));builder.environment().put("PYTHONDONTWRITEBYTECODE","1");
        Process child;
        try {child=builder.start();} catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("Install a working CPU Python runtime with NumPy, SciPy, pandas and scikit-learn, then set --python");}
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original SpaGE exceeded --timeout-seconds. Allow more time or reduce the requested genes");
        } finally {
            if (child.isAlive()) {
                var children=OwnedProcesses.descendants(child).toList();children.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();for(var h:children) if(h.isAlive()) h.onExit().get(10,TimeUnit.SECONDS);
            }
            Files.deleteIfExists(script);
        }
        if (child.exitValue()!=0) {
            Path diagnostic=work.resolve("diagnosis.txt");
            String msg=Files.isRegularFile(diagnostic)?Files.readString(diagnostic).strip():"SpaGE failed. Inspect caller.log and the selected gene/axis settings";
            if (child.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(msg);
            throw new IOException(msg);
        }
        var files=new ArrayList<>(List.of("predictions.tsv","diagnostics.tsv","run-summary.tsv","runtime.tsv"));
        if (mode.equals("leave-one-out")) files.add("metrics.tsv");
        for (String file:files) if (!Files.isRegularFile(work.resolve(file))||Files.size(work.resolve(file))==0)
            throw new IOException("Original result missing "+file+". Inspect caller.log");
        for (String note:Files.readAllLines(work.resolve("warnings.txt"))) if (!note.isBlank()) warnings.add("WARNING. "+note);
        appendRuntimeWarnings(work.getParent().resolve("caller.log"), warnings);
        Files.delete(work.resolve("warnings.txt"));
    }

    static void appendRuntimeWarnings(Path log, List<String> warnings) throws IOException {
        int angles = 0, other = 0;
        try (var lines = Files.newBufferedReader(log)) {
            String line;
            while ((line = lines.readLine()) != null) {
                if (line.contains("principal_vectors.py:") && line.contains("RuntimeWarning: invalid value encountered in arccos")) angles++;
                else if (line.contains("RuntimeWarning:")) other++;
            }
        }
        if (angles > 0) warnings.add("WARNING. SpaGE reported " + angles + " undefined principal-vector angle calculation(s). "
            + "The predictor selects vectors using their cosine similarities. Inspect retained_pv in run-summary.tsv and support in diagnostics.tsv.");
        if (other > 0) warnings.add("WARNING. SpaGE emitted " + other + " additional numerical runtime warning(s). "
            + "Inspect caller.log and diagnostics.tsv before using the predictions.");
    }
}
