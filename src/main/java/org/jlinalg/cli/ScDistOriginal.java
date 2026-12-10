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

/** Runs the installed scDist release with a shared cell-aligned design. */
final class ScDistOriginal {
    private static final String INPUTS = """
              (--expression FILE | --expression-rds TRUSTED.rds) --metadata FILE --condition COL --clusters COL --out NEW
              [--covariates COL1,COL2] [--random-effects COL1,COL2] [--categorical COL1,COL2]
              [--condition-type categorical|numeric] [--reference LEVEL] [--weights FILE]
              [--pcs 20] [--min-cells 20] [--truncate false] [--seed 1] [--version 1.1.5]
              [--rscript PATH] [--r-library DIR] [--timeout-seconds 14400]
            Expression is a normalized gene-by-cell TSV, starting with gene. Metadata starts with cell.
            Trusted RDS may contain a numeric matrix or numeric Matrix with gene and cell names. Cell IDs must match.
            Weights use gene and weight. Categorical conditions use the second fitted coefficient.
            See docs/literature/scdist/ORIGINAL.md for installation and interpretation.
            """;
    static final String HELP = "scdist fit-original [--export-loadings true|false]\n" + INPUTS
            + "Writes results.tsv, components.tsv, genes.tsv, cluster-status.tsv and fit.rds. Enable loadings.tsv for gene/PC loadings.\n";
    static final String COMPARE_HELP = "scdist compare-original\n" + INPUTS
            + "Requires tidyverse. Writes cell-type-distances.tsv, condition-distances.tsv, comparison-status.tsv and comparison.rds.\n";
    private static final String SETUP = "Install scDist 1.1.5 with tools/literature/scdist/runtime_install.py "
            + "and select its --rscript and --r-library. See docs/literature/scdist/ORIGINAL.md.";
    private static final Set<String> OPTIONS = Set.of("expression","expression-rds","metadata","condition","clusters","out",
            "covariates","random-effects","categorical","condition-type","reference","weights","pcs","min-cells",
            "truncate","seed","export-loadings","loadings","rscript","r-library","version","timeout-seconds");

    private ScDistOriginal() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        return run("fit-original",args,out,err);
    }
    static int runComparison(String[] args, PrintStream out, PrintStream err) {
        return run("compare-original",args,out,err);
    }
    private static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help","help","-h").contains(args[0])) {
            out.print(op.equals("fit-original") ? HELP : COMPARE_HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("scdist",op,opts,out,err,
                    (work, manifest, warnings) -> execute(op,opts,work,manifest,warnings));
        } catch (IllegalArgumentException error) {
            err.println("FAIL2. " + error.getMessage() + ". See scdist " + op + " --help.");
            return 2;
        }
    }
    private static Path file(Map<String,String> opts, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new IOException("Missing --" + key + " input " + p);
        return p;
    }
    private static Path resource(Path dir,String name) throws IOException {
        Path dst = dir.resolve(name);
        try (var in = ScDistOriginal.class.getResourceAsStream("/org/jlinalg/cli/scdist/" + name)) {
            if (in == null) throw new IOException("Packaged resource missing: " + name + ". Restore the application JAR");
            Files.copy(in,dst);
        }
        return dst;
    }
    private static void execute(String op, Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        boolean compare = op.equals("compare-original");
        if (!opts.getOrDefault("version","1.1.5").equals("1.1.5"))
            throw new IOException("Select the qualified --version 1.1.5");
        if (opts.containsKey("loadings") && opts.containsKey("export-loadings"))
            throw new IOException("Choose one spelling of --export-loadings");
        if (compare && (opts.containsKey("loadings") || opts.containsKey("export-loadings")))
            throw new IOException("--export-loadings is available with fit-original");
        boolean loadings = FollowupSupport.bool(opts,opts.containsKey("loadings") ? "loadings" : "export-loadings",false);
        String type = opts.getOrDefault("condition-type","categorical");
        if (!Set.of("categorical","numeric").contains(type))
            throw new IOException("Choose --condition-type categorical or numeric");
        if (type.equals("numeric") && opts.containsKey("reference"))
            throw new IOException("Use --reference only for a categorical condition");
        String condition = FollowupSupport.required(opts,"condition"), cluster = FollowupSupport.required(opts,"clusters");
        int pcs = FollowupSupport.integer(opts,"pcs",20,1,Integer.MAX_VALUE);
        int min = FollowupSupport.integer(opts,"min-cells",20,1,Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(opts,"seed",1,0,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",14400,1,604800);
        boolean truncate = FollowupSupport.bool(opts,"truncate",false);
        if (opts.containsKey("expression") == opts.containsKey("expression-rds"))
            throw new IOException("Supply exactly one of --expression FILE or --expression-rds TRUSTED.rds");
        boolean rds = opts.containsKey("expression-rds");
        Path expression = file(opts,rds ? "expression-rds" : "expression"), metadata = file(opts,"metadata");
        Path weights = opts.containsKey("weights") ? file(opts,"weights") : null;
        manifest.put("requested_scDist","1.1.5");
        manifest.put("expression_format",rds ? "trusted_rds" : "tsv");
        manifest.put("expression_sha256",FollowupSupport.hash(expression));
        manifest.put("metadata_sha256",FollowupSupport.hash(metadata));
        if (weights != null) manifest.put("weights_sha256",FollowupSupport.hash(weights));
        String lib = opts.getOrDefault("r-library",System.getenv().getOrDefault("SCDIST_R_LIBRARY",""));
        if (!lib.isEmpty()) {
            Path path = Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Requested R library does not exist. " + SETUP);
            lib = path.toString();
        }
        String r = FollowupSupport.executable(opts.getOrDefault("rscript",System.getenv().getOrDefault("SCDIST_RSCRIPT","Rscript")));
        Path stage = Files.createTempDirectory(work,".scdist-");
        try {
            Path bridge = resource(stage,"original.R");
            if (compare) resource(stage,"compare-original.R");
            var command = new ArrayList<>(List.of(r,"--vanilla",bridge.toString(),op,lib,expression.toString(),
                    metadata.toString(),condition,cluster,opts.getOrDefault("covariates",""),
                    opts.getOrDefault("random-effects",""),opts.getOrDefault("categorical",""),
                    opts.getOrDefault("reference",""),type,Integer.toString(pcs),Integer.toString(min),
                    Boolean.toString(truncate),weights == null ? "" : weights.toString(),Integer.toString(seed),
                    Boolean.toString(loadings),work.toAbsolutePath().toString(),rds ? "rds" : "tsv"));
            runR(command,stage,work.getParent().resolve("original.log"),timeout,op);
            var outputs = new ArrayList<>(List.of("settings.tsv","design.tsv"));
            outputs.addAll(compare ? List.of("cell-type-distances.tsv","condition-distances.tsv","comparison-status.tsv","comparison.rds")
                    : List.of("results.tsv","components.tsv","genes.tsv","fit.rds","cluster-status.tsv"));
            if (loadings) outputs.add("loadings.tsv");
            for (String name : outputs) {
                Path p = work.resolve(name);
                if (!Files.isRegularFile(p) || Files.size(p) == 0) throw new IOException("Original " + op + " omitted " + name + "; inspect original.log");
            }
            Path notes = work.resolve("source-warnings.txt");
            if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
        } finally { FollowupSupport.removeTree(stage); }
    }
    private static void runR(List<String> command,Path stage,Path log,int timeout,String op) throws Exception {
        var builder = new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for (String variable : List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"))
            builder.environment().put(variable,"1");
        Process process;
        try { process = builder.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Unable to launch Rscript. " + SETUP); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("scDist " + op + " timed out. Inspect original.log and --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue() != 0) {
            String detail;
            try (var lines = Files.lines(log)) { detail = lines.filter(s -> !s.isBlank()).reduce((a,b) -> b).orElse("No R diagnostic"); }
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
            throw new IOException(detail + ". See original.log and check the " + op + " design");
        }
    }
}
