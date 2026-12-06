/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Versioned interaction data and the two paper-specific OmniPath annotation workflows. */
final class OmniPathCli {
    private OmniPathCli() { }

    private static final String HELP = """
        omnipath intercell --interactions INTERACTIONS.tsv --transmitters TRANS.tsv --receivers REC.tsv
            [--python PYTHON] [--timeout-seconds N] --out NEW_DIR
        omnipath ligrec --network INTERCELL.tsv (--gene-means MEANS.tsv | --expression EXPRESSION.tsv)
            [--complex-policy min|all] --out NEW_DIR
        omnipath tf-target --interactions COLLECTION.tsv --genes QUERY.tsv --genedb GENES.tsv
            --collection global|pancancer [--min-confidence A|B|C|D] --out NEW_DIR

        intercell runs the original OmniPath Python client on three captured resource tables.
        ligrec prepares expression-supported symbol pairs for Squidpy and retains the original evidence.
        MEANS.tsv has gene and mean_expression columns. EXPRESSION.tsv has gene and one column per cell.
        tf-target annotates exact gene symbols against an exported oncoEnrichR TF-target collection.
        QUERY.tsv has one gene column. Tables use tabs, a header, and optional .gz compression.
        SKIP3 means an input or required runtime is unavailable. See WARNINGS.md for the action to take.
        FAIL2 means a request or input failed validation. Supply corrected inputs in a fresh output directory.
        """;
    private static final Map<String,Set<String>> OPTIONS = Map.of(
        "intercell", Set.of("interactions","transmitters","receivers","python","timeout-seconds","out"),
        "ligrec", Set.of("network","gene-means","expression","complex-policy","out"),
        "tf-target", Set.of("interactions","genes","genedb","collection","min-confidence","out"));
    private static final List<String> INPUTS = List.of("interactions","transmitters","receivers","network",
            "gene-means","expression","genes","genedb");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String op = args[0];
            if (!OPTIONS.containsKey(op)) throw new IllegalArgumentException("Choose intercell, ligrec or tf-target");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), OPTIONS.get(op));
            var required = switch (op) {
                case "intercell" -> List.of("interactions","transmitters","receivers");
                case "tf-target" -> List.of("interactions","genes","genedb","collection");
                default -> List.of("network");
            };
            for (String key : required) FollowupSupport.required(opts,key);
            int[] exit = {0};
            FollowupSupport.externalTransaction(opts,"omnipath-"+op,(stage,manifest) -> {
                Path work = Files.createDirectory(stage.resolve("work"));
                try {
                    Map<String,String> hashes = inputHashes(opts);
                    manifest.put("input_sha256",hashes);
                    switch (op) {
                        case "intercell" -> intercell(opts,work,stage,manifest);
                        case "ligrec" -> OmniPathLigrec.run(opts,work,manifest);
                        case "tf-target" -> OmniPathTfTargets.run(opts,work,manifest);
                        default -> throw new AssertionError(op);
                    }
                    if (!hashes.equals(inputHashes(opts))) throw new IOException("An input changed during the analysis");
                    try (var outputs = Files.list(work)) {
                        for (Path file : outputs.toList()) Files.move(file,stage.resolve(file.getFileName()));
                    }
                    manifest.put("analysis_status","completed");
                } catch (IOException | IllegalArgumentException failure) {
                    boolean missing = failure instanceof NoSuchFileException || failure instanceof AccessDeniedException
                            || failure instanceof Unavailable;
                    exit[0] = missing ? 3 : 2;
                    String problem = (missing ? "SKIP3. " : "FAIL2. ") + failure.getMessage();
                    String action = missing ? "Supply the missing readable input or install the required runtime if permitted."
                            : "Check the reported input columns, collection and settings.";
                    String warning = problem + "\n" + action + " Rerun in a new output directory.\n";
                    Files.writeString(stage.resolve("WARNINGS.md"),warning);
                    manifest.put("analysis_status", missing ? "skipped" : "failed");
                    err.print(warning);
                } finally {
                    try (var contents = Files.list(work)) {
                        for (Path file : contents.toList()) Files.delete(file);
                    }
                    Files.delete(work);
                }
            });
            if (exit[0] == 0) {
                out.println("Wrote OmniPath results to " + opts.get("out"));
                Path warnings = Path.of(opts.get("out"),"WARNINGS.md");
                if (Files.isRegularFile(warnings)) err.print(Files.readString(warnings));
            }
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See omnipath --help.");
            return 2;
        }
    }

    private static Map<String,String> inputHashes(Map<String,String> opts) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        for (String name : INPUTS) {
            if (!opts.containsKey(name)) continue;
            Path path = Path.of(opts.get(name));
            if (!Files.isRegularFile(path) || !Files.isReadable(path))
                throw new Unavailable("Cannot read --" + name + " " + path);
            hashes.put(name,FollowupSupport.hash(path));
        }
        return hashes;
    }

    private static void intercell(Map<String,String> opts, Path work, Path stage, Map<String,Object> manifest) throws Exception {
        int timeout = opts.containsKey("timeout-seconds") ? FollowupSupport.integer(opts,"timeout-seconds",0,1,Integer.MAX_VALUE) : 0;
        Path driver = work.resolve("intercell.py");
        try (var resource = OmniPathCli.class.getResourceAsStream("/org/jlinalg/omics/omnipath/intercell.py")) {
            if (resource == null) throw new IOException("The JAR is missing its OmniPath Python driver");
            Files.copy(resource,driver);
        }
        String python = opts.getOrDefault("python",System.getenv().getOrDefault("OMNIPATH_PYTHON","python"));
        List<String> command = new ArrayList<>(List.of(FollowupSupport.executable(python),"-B",driver.toString()));
        for (String key : List.of("interactions","transmitters","receivers")) {
            command.add("--"+key);
            command.add(Path.of(opts.get(key)).toAbsolutePath().toString());
        }
        Path result = work.resolve("intercell.tsv");
        command.addAll(List.of("--out",result.toString()));
        Path log = stage.resolve("runtime.log");
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                .redirectOutput(log.toFile()).start();
        } catch (IOException missing) {
            throw new Unavailable("Could not start --python " + python + ". Set it to the OmniPath interpreter");
        }
        try {
            if (timeout == 0) process.waitFor();
            else if (!process.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("Original OmniPath exceeded --timeout-seconds; see runtime.log");
            int status = process.exitValue();
            manifest.put("upstream_exit",status);
            if (status != 0) {
                String reason = "Original OmniPath exited " + status + "; see runtime.log";
                try (var lines = Files.lines(log)) {
                    reason = lines.filter(s -> !s.isBlank()).reduce((a,b) -> b).orElse(reason);
                }
                if (status == 3) throw new Unavailable(reason);
                throw new IOException(reason);
            }
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().onExit().join();
            }
            Files.deleteIfExists(driver);
        }
        try (var table = new OmniPathTable(result)) {
            for (String col : List.of("source","target","genesymbol_intercell_source","genesymbol_intercell_target"))
                table.column(col);
            int n = 0;
            while (table.next() != null) n++;
            if (n == 0) throw new IOException("Original OmniPath returned an empty intercell network; check the snapshots");
            manifest.put("intercell_rows",n);
        }
        reportDirections(Path.of(opts.get("interactions")),work,manifest);
    }

    static void reportDirections(Path input, Path work, Map<String,Object> manifest) throws IOException {
        long directed = 0, undirected = 0, unknown = 0;
        try (var table = new OmniPathTable(input)) {
            int column = table.column("is_directed");
            String[] row;
            while ((row = table.next()) != null) {
                String value = row[column].strip().toLowerCase(Locale.ROOT);
                switch (value) {
                    case "true", "1" -> directed++;
                    case "false", "0" -> undirected++;
                    default -> unknown++;
                }
            }
        }
        manifest.put("directed_input_rows",directed);
        manifest.put("undirected_input_rows",undirected);
        manifest.put("unclassified_direction_rows",unknown);
        if (directed > 0 && undirected > 0 || unknown > 0) {
            String warning = "WARNING: OmniPath 1.0.12 can omit directed interactions during its intercell join when "
                + "the input contains both directed and undirected rows. This table contains "
                + directed + " directed, " + undirected + " undirected and " + unknown + " unclassified rows. "
                + "The output preserves the original client result. To inspect directed evidence, filter the "
                + "original interactions by is_directed and rerun each direction subset in a new directory "
                + "with the same transmitter and receiver tables. Compare source and target IDs across runs.\n";
            Files.writeString(work.resolve("WARNINGS.md"),warning);
            manifest.put("upstream_direction_warning",true);
        }
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }
}
