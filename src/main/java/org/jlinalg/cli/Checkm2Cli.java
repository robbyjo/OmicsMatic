/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Checkm2Runtime.readable;
import static org.jlinalg.cli.Checkm2Runtime.require;

/** CheckM2 quality estimates and comparison to external observations. */
public final class Checkm2Cli {
    private Checkm2Cli() {}

    private static final String HELP = """
            checkm2 run --assemblies DIR --runtime DIR --database FILE --out NEW [--timeout-seconds N]
            checkm2 report --input quality_report.tsv --out NEW
            Optional for both commands  --reference FILE [--mapping FILE]
            Run the original 1.0.2 CPU profile on Linux x86-64 with database v2.
            Use a directory containing only *.fa, *.fna or *.fasta assemblies, optionally gzipped.
            Install with docs/literature/checkm2/install.py where permitted.
            Report imports the default 14-column nucleotide output, plain or gzipped.
            Supply a P054-style reference table and optional Name and bin mapping in TSV format.
            WARNING. The strict >90% completeness and <5% contamination comparison uses reported
            scores only. Check RNA evidence and paper-specific criteria separately for MAG quality.
            SKIP3. Supply missing readable inputs or install the locked runtime if permitted.
            FAIL2. Check identifiers, model version, report format, logs and output directory.
            See docs/literature/checkm2.md for reference checks and examples.
            checkm2 bakta-counts --input features.tsv [--summary report.txt] --out NEW
            checkm2 p054-quality --input mags_shallow_all.tsv --out NEW
            Recount final Bakta 1.8.1 RNA types (database 5.0 full) or screen published P054 counts.
            No annotation or model fitting. Review WARNINGS.md and docs/literature/bakta-counts.md.
            """;

    private static final Set<String> RESULT = Set.of("quality_report.tsv", "quality.tsv", "summary.tsv",
            "comparison.tsv", "reference-summary.tsv", "checkm2.log", "counts.tsv", "screens.tsv");

    private static Path absolute(Map<String,String> opts, String key) {
        return Path.of(required(opts,key)).toAbsolutePath().normalize();
    }

    private static void analyze(Map<String,String> opts, String operation, Path stage,
                                Map<String,Object> meta, List<String> warnings) throws IOException, InterruptedException {
        var files = new TreeMap<String,Path>();
        var hashes = new TreeMap<String,String>();
        require(!opts.containsKey("mapping") || opts.containsKey("reference"), "Supply --reference with --mapping");
        for (String key : List.of("input", "mapping", "reference", "summary")) {
            if (!opts.containsKey(key)) continue;
            Path file = readable(absolute(opts,key));
            files.put(key,file);
            hashes.put(key,hash(file));
        }
        meta.put("input_sha256", hashes);
        switch (operation) {
            case "bakta-counts" -> BaktaCounts.run(files.get("input"), files.get("summary"), stage, warnings);
            case "p054-quality" -> BaktaSurvey.run(files.get("input"), stage, warnings);
            default -> scores(opts, operation.equals("run"), stage, meta, warnings, files);
        }
        for (var entry : files.entrySet())
            require(hashes.get(entry.getKey()).equals(hash(entry.getValue())), "Input changed --" + entry.getKey());
    }

    private static void scores(Map<String,String> opts, boolean run, Path stage, Map<String,Object> meta,
                               List<String> warnings, Map<String,Path> files) throws IOException, InterruptedException {
        List<Checkm2Reports.Row> rows;
        if (run) {
            int seconds = integer(opts,"timeout-seconds",43200,1,604800);
            rows = Checkm2Runtime.predict(absolute(opts,"runtime"), absolute(opts,"database"),
                    absolute(opts,"assemblies"),stage,seconds,meta,warnings);
        } else {
            warnings.add("WARNING. Import cannot confirm the caller version, input membership, settings or "
                    + "completion. Verify the original run logs and database before interpreting the results.");
            rows = Checkm2Reports.parse(files.get("input"), warnings);
        }
        meta.put("reported_bins", rows.size());
        if (files.containsKey("reference"))
            Checkm2Comparison.write(stage, rows, files.get("reference"), files.get("mapping"), warnings);
        Checkm2Reports.write(stage, rows);
    }

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Set.of("--help","-h").contains(args[0])
                || args.length > 1 && Set.of("run","report","bakta-counts","p054-quality").contains(args[0]) && Set.of("--help","-h").contains(args[1])) {
            output.print(HELP);
            return 0;
        }
        try {
            boolean run = args[0].equals("run");
            var keys = new HashSet<>(Set.of("out"));
            switch (args[0]) {
                case "run", "report" -> keys.addAll(Set.of("reference", "mapping"));
                case "bakta-counts" -> keys.add("summary");
                case "p054-quality" -> { }
                default -> throw new IOException("Choose run, report, bakta-counts or p054-quality");
            }
            var mandatory = run ? List.of("assemblies","runtime","database") : List.of("input");
            keys.addAll(mandatory);
            if (run) keys.add("timeout-seconds");
            var opts = options(Arrays.copyOfRange(args,1,args.length),keys);
            for (String key : mandatory) required(opts,key);
            var warnings = new ArrayList<String>();
            int[] exit = {0};
            externalTransaction(Map.of("out",required(opts,"out")),"checkm2 " + args[0],(root,meta) -> {
                Path stage = Files.createDirectory(root.resolve("staging")).toAbsolutePath();
                meta.put("options", opts);
                if (run || args[0].equals("report")) warnings.add("WARNING. The strict pair uses reported completeness >90% and contamination <5%. "
                        + "These scores alone cannot determine MIMAG class. Check RNA evidence and study criteria.");
                String status;
                try {
                    analyze(opts,args[0],stage,meta,warnings);
                    status = "completed";
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip = ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore missing files or install the locked runtime if permitted. "
                            : "FAIL2. Check the inputs, report format, identifiers, reference and any runtime logs. ")
                            + message(ex) + ". See checkm2 --help and use a new output directory.");
                }
                for (String name : RESULT) {
                    Path p = stage.resolve(name);
                    if (Files.isRegularFile(p) && (exit[0] == 0 || name.equals("checkm2.log")))
                        Files.move(p, root.resolve(name));
                }
                FollowupSupport.removeTree(stage);
                meta.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + exit[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# checkm2 " + args[0] + " — " + status + "\n\n"
                        + String.join("\n\n",warnings) + "\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            error.println("FAIL2. " + message(ex) + ". See checkm2 --help. Use a fresh output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
