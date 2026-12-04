/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class CrumblrCli {
    private CrumblrCli() { }
    private static final String HELP = """
            crumblr --method transform|model --version 0.99.6|1.4.5 --counts counts.tsv --out NEW_DIR
              Counts start with sample followed by population columns. Native CLR uses pseudocount 0.5.
              Optional --pseudocount X --tau X. Version 1.4.5 supports --transform clr|clr_2class
              and CLR weight regularization with --max-ratio X --quantile P.
              model requires --samples metadata.tsv --formula '~ scale(Age) + Sex + diagnosis'
              --coefficient NAME. Optional --reference column=level and --age-column Age for
              post-adjustment lifespan trends. Select R with --rscript PATH and --r-library DIR.
              See docs/crumblr.md for historical weights, sample alignment and required actions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var modelOptions = Set.of("samples","formula","coefficient","reference","age-column","rscript","r-library","timeout-minutes");
            var allowed = new HashSet<>(Set.of("method","version","counts","out","pseudocount","tau","transform","max-ratio","quantile"));
            allowed.addAll(modelOptions);
            var o = options(args,allowed);
            String method = required(o,"method"), version = required(o,"version");
            if (!Set.of("0.99.6","1.4.5").contains(version) || !Set.of("transform","model").contains(method))
                throw new IOException("Select a supported crumblr version and method.");
            boolean historical = version.equals("0.99.6"), model = method.equals("model");
            String transform = o.getOrDefault("transform","clr");
            if (!Set.of("clr","clr_2class").contains(transform)) throw new IOException("Unknown count transform.");
            boolean binary = transform.equals("clr_2class");
            if (historical && binary) throw new IOException("Version 0.99.6 supports CLR only.");
            if ((historical || binary) && (o.containsKey("max-ratio") || o.containsKey("quantile")) || binary && o.containsKey("tau"))
                throw new IOException("Weight controls are incompatible with the selected upstream method.");
            if (!model && !Collections.disjoint(o.keySet(),modelOptions)) throw new IOException("Model-only option supplied for a transform.");
            if (model) for (String key : List.of("samples","formula","coefficient")) required(o,key);
            int[] code = {0};
            externalTransaction(o,"crumblr",(dir,manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                List<String> warnings = new ArrayList<>();
                try {
                    var hashes = new LinkedHashMap<String,String>();
                    Path counts = Path.of(required(o,"counts")).toRealPath();
                    hashes.put(counts.toString(),hash(counts));
                    manifest.put("source_sha256",hashes);
                    Path results = Files.createDirectory(work.resolve("results"));
                    int empty = CrumblrTransform.write(counts,results,number(o,"pseudocount",0.5),
                            number(o,"quantile",0.05),number(o,"max-ratio",5),number(o,"tau",1),historical,binary);
                    if (empty > 0) warnings.add(empty+" sample(s) contain no observed nuclei. Their CLR is determined entirely by the pseudocount. Check input and inclusion.");
                    if (model) {
                        Path meta = Path.of(required(o,"samples")).toRealPath();
                        hashes.put(meta.toString(),hash(meta));
                        fit(o,version,meta,work,results,dir);
                        Path notices = results.resolve("warnings.txt");
                        if (Files.isRegularFile(notices)) warnings.add(Files.readString(notices).strip());
                    }
                    for (var input : hashes.entrySet())
                        if (!hash(Path.of(input.getKey())).equals(input.getValue())) throw new IOException("An input changed during analysis.");
                    Files.move(results,dir.resolve("results"));
                } catch (Exception e) {
                    code[0] = e instanceof Missing ? 3 : 2;
                    warnings.add((code[0]==3 ? "SKIPPED. " : "ERROR. ")+e.getMessage());
                } finally {
                    try (var paths = Files.walk(work)) {
                        for (Path path : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(path);
                    }
                }
                manifest.put("analysis_status",code[0]==3 ? "skipped" : code[0]==2 ? "failed" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                if (!warnings.isEmpty()) {
                    String text = "WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",warnings)+"\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),text);
                    err.print(text);
                }
            });
            return code[0];
        } catch (Exception e) { err.println("ERROR. "+e.getMessage()); return 2; }
    }

    private static void fit(Map<String,String> o,String version,Path metadata,Path work,Path results,Path dir) throws Exception {
        Path script = work.resolve("crumblr-fit.R");
        try (var stream = CrumblrCli.class.getResourceAsStream("crumblr-fit.R")) {
            if (stream == null) throw new IOException("Packaged crumblr model script is missing.");
            Files.copy(stream,script);
        }
        String lib = o.getOrDefault("r-library","");
        if (!lib.isEmpty()) lib = Path.of(lib).toAbsolutePath().normalize().toString();
        var cmd = List.of(executable(o.getOrDefault("rscript","Rscript")),"--vanilla",script.toString(),version,results.toString(),
                metadata.toString(),o.get("formula"),o.get("coefficient"),o.getOrDefault("reference",""),o.getOrDefault("age-column",""),lib);
        var builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("R.log").toFile());
        builder.environment().put("OMP_NUM_THREADS","1");
        builder.environment().put("OPENBLAS_NUM_THREADS","1");
        int minutes = integer(o,"timeout-minutes",120,1,1440);
        Process p;
        try { p = builder.start(); } catch (IOException e) { throw new Missing("Install R or provide its executable using --rscript."); }
        try {
            if (!p.waitFor(minutes,TimeUnit.MINUTES)) throw new IOException("Model timed out. Review R.log before retrying.");
            if (p.exitValue()==3) throw new Missing("Install the variancePartition version listed in R.log and docs/crumblr.md, or run the native transform.");
            if (p.exitValue()!=0 || !Files.isRegularFile(results.resolve("coefficients.tsv")))
                throw new IOException("Model failed. Review R.log for the specific input, design or runtime error.");
        } finally {
            if (p.isAlive()) { OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly); p.destroyForcibly(); p.waitFor(); }
        }
    }
    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }
}
