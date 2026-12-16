/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Calls Bioconductor scater on a trusted, local SingleCellExperiment RDS. */
final class ScaterOriginal {
    static final String RESOURCE = "/org/jlinalg/scater/original.R";
    static final String HELP = """
            scater pca-original --sce FILE.rds --out NEW [--assay logcounts] [--features FILE | --ntop N]
                [--components 50] [--scale true|false] [--backend default|exact|irlba] [--seed N]
            scater umap-original --sce FILE.rds --out NEW [--dimred NAME [--use-dims N] |
                --assay logcounts [--features FILE | --ntop N] [--scale true|false]]
                [--components 2] [--neighbors 15] [--min-dist X] [--threads N] [--seed N]
            Both use scater 1.34.0 and accept --rscript PATH, --r-library DIR and --timeout-seconds N.
            Features are literal feature IDs, one per line. Output includes sce.rds and embedding.tsv.
            See docs/literature/scater/ORIGINAL.md for installation and backing-file requirements.
            """;

    private ScaterOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (!Set.of("pca-original", "umap-original").contains(args[0])) {
            err.println("FAIL2. Choose scater pca-original or umap-original.");
            return 2;
        }
        try {
            var allowed = new java.util.HashSet<>(Set.of("sce","out","assay","features","ntop","scale",
                    "seed","components","rscript","r-library","timeout-seconds"));
            allowed.addAll(args[0].equals("pca-original") ? List.of("backend") :
                    List.of("dimred","use-dims","neighbors","min-dist","threads"));
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("scater", args[0], options, out, err,
                    (work, manifest, warnings) -> execute(args[0], options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See scater " + args[0] + " --help.");
            return 2;
        }
    }

    private static Path input(String key, Map<String,String> options) throws IOException {
        Path path = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable --" + key + " file at " + path);
        return path;
    }

    private static void execute(String op, Map<String,String> options, Path work,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        if (options.containsKey("features") && options.containsKey("ntop"))
            throw new IllegalArgumentException("Choose either --features or --ntop");
        if (options.containsKey("dimred") && List.of("assay","features","ntop","scale").stream().anyMatch(options::containsKey))
            throw new IllegalArgumentException("Choose --dimred or expression assay/feature options");
        if (options.containsKey("use-dims") && !options.containsKey("dimred"))
            throw new IllegalArgumentException("--use-dims requires --dimred");
        for (String name : List.of("components","ntop","neighbors","threads","use-dims","seed"))
            if (options.containsKey(name)) FollowupSupport.integer(options, name, 0,
                    name.equals("seed") ? 0 : name.equals("neighbors") ? 2 : 1, Integer.MAX_VALUE);
        if (!Set.of("true","false").contains(options.getOrDefault("scale","false")))
            throw new IllegalArgumentException("--scale expects true or false");
        if (!Set.of("default","exact","irlba").contains(options.getOrDefault("backend","default")))
            throw new IllegalArgumentException("--backend expects default, exact or irlba");
        if (options.containsKey("min-dist")) {
            double value = Double.parseDouble(options.get("min-dist"));
            if (!Double.isFinite(value) || value < 0) throw new IllegalArgumentException("--min-dist must be finite and nonnegative");
        }
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        Path sce = input("sce", options);
        String executable = FollowupSupport.executable(options.getOrDefault("rscript", "Rscript"));
        Path worker = work.resolve("original.R");
        Path log = work.getParent().resolve("upstream.log");
        try (var source = ScaterOriginal.class.getResourceAsStream(RESOURCE)) {
            if (source == null) throw new IOException("Rebuild with the scater R worker resource");
            Files.copy(source, worker);
        }
        var command = new ArrayList<>(List.of(executable,"--vanilla",worker.toAbsolutePath().toString(),
                op,work.toAbsolutePath().toString(),"sce",sce.toString()));
        manifest.put("sce_sha256", FollowupSupport.hash(sce));
        manifest.put("worker_sha256", FollowupSupport.hash(worker));
        manifest.put("provider", "Bioconductor scater 1.34.0");
        manifest.put("rscript", executable);
        if (options.containsKey("features")) {
            Path features = input("features", options);
            command.addAll(List.of("features", features.toString()));
            manifest.put("features_sha256", FollowupSupport.hash(features));
        }
        if (options.containsKey("r-library")) {
            Path path = Path.of(options.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library " + path);
            command.addAll(List.of("r-library",path.toString()));
        }
        for (String key : List.of("assay","dimred","use-dims","components","scale","backend","seed","ntop","neighbors","threads","min-dist"))
            if (options.containsKey(key)) command.addAll(List.of(key, options.get(key)));
        try {
            Process child;
            try {
                child = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Set --rscript to the scater 1.34.0 installation");
            }
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("scater timed out. Increase --timeout-seconds");
            } finally {
                if (child.isAlive()) {
                    child.destroyForcibly();
                    child.waitFor();
                }
            }
            String last = "";
            try (var reader = Files.newBufferedReader(log)) {
                for (String line; (line = reader.readLine()) != null;) {
                    if (!line.isBlank()) last = line.strip();
                    if (line.startsWith("WARNING. ")) warnings.add(line.substring(9));
                }
            }
            if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(last);
            if (child.exitValue() != 0) throw new IOException("scater failed. " + last);
            var products = new ArrayList<>(List.of("embedding.tsv","sce.rds","runtime.tsv"));
            if (op.equals("pca-original")) products.addAll(List.of("loadings.tsv","variance.tsv"));
            for (String name : products) {
                Path file = work.resolve(name);
                if (!Files.isRegularFile(file) || Files.size(file) == 0) throw new IOException("Missing scater output " + name);
                manifest.put(name + "_sha256", FollowupSupport.hash(file));
            }
        } finally {
            Files.deleteIfExists(worker);
        }
    }
}
