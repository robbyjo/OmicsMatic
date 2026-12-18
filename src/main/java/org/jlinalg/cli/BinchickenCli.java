/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Native sample selection from an already prepared unbinned feature table. */
public final class BinchickenCli {
    private BinchickenCli() {}
    private static final String HELP = """
            binchicken neighbors --input unbinned.otu_table.tsv --samples read_size.csv --out NEW
                [--min-sequence-coverage 10] [--max-recovery-samples 10] [--coassembly-samples-list FILE]
            Single-sample groups as in Bin Chicken 0.9.6. Input columns (tab-separated)
                gene  sample  sequence  num_hits  coverage  taxonomy  found_in
            The CSV has sample,read_size with no header. The optional focal list has one name per line.
            The limit includes the focal sample. Tied neighbors at the cutoff use ascending names.
            WARNING. Inspect ties.tsv and WARNINGS.md before comparing selections across runs.
            SKIP3. Restore missing readable inputs. FAIL2. Check formats, options and output directory.
            See docs/literature/binchicken.md for the ranking method and validation scope.
            """;

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("neighbors")) throw new IllegalArgumentException("Expected binchicken neighbors");
            var o = options(Arrays.copyOfRange(args,1,args.length), Set.of("input","samples","out",
                    "coassembly-samples-list","min-sequence-coverage","max-recovery-samples"));
            Path input = Path.of(required(o,"input"));
            Path samples = Path.of(required(o,"samples"));
            Path subset = o.containsKey("coassembly-samples-list") ? Path.of(required(o,"coassembly-samples-list")) : null;
            int minimum = integer(o,"min-sequence-coverage",10,0,Integer.MAX_VALUE);
            int limit = integer(o,"max-recovery-samples",10,1,Integer.MAX_VALUE);
            var warnings = new ArrayList<String>();
            transaction(o,"binchicken-neighbors",(directory, manifest) -> {
                var hashes = new LinkedHashMap<String,String>();
                for (String key : List.of("input", "samples", "coassembly-samples-list")) {
                    if (!o.containsKey(key)) continue;
                    Path file = Path.of(o.get(key));
                    if (Files.isDirectory(file)) throw new IOException("Expected a file at " + file);
                    Object prior = ((Map<?,?>) manifest.get("input_sha256")).get(key);
                    hashes.put(key, prior instanceof String h ? h : hash(file));
                }
                new BinchickenNeighbors(samples, warnings).write(input, subset, directory, minimum, limit);
                for (var entry : hashes.entrySet())
                    if (!hash(Path.of(o.get(entry.getKey()))).equals(entry.getValue()))
                        throw new IOException("Input changed during the run. Retry with stable files");
                manifest.put("input_sha256", hashes);
                manifest.put("binchicken_version", "0.9.6");
                manifest.put("max_coassembly_samples", 1);
                manifest.put("max_recovery_samples", limit);
                manifest.put("min_sequence_coverage", minimum);
                manifest.put("tie_break", "ascending UTF-8 sample name");
                manifest.put("analysis_status", "completed");
                Files.writeString(directory.resolve("WARNINGS.md"), warnings.isEmpty() ? "# No warnings\n"
                        : "# WARNING\n\n- " + String.join("\n- ", warnings) + "\n");
                Files.writeString(directory.resolve("analysis-status.json"),
                        "{\"status\":\"completed\",\"warnings\":" + warnings.size() + "}\n");
            });
            for (String message : warnings) error.println("WARNING. " + message);
            output.println("Bin Chicken sample selection completed in " + o.get("out"));
            return 0;
        } catch (NoSuchFileException | AccessDeniedException e) {
            error.println("WARNING. ANALYSIS SKIPPED (SKIP3). " + e
                    + ". Restore readable profile and sample files and check output permissions.");
            return 3;
        } catch (Exception e) {
            error.println("ERROR. ANALYSIS FAILED (FAIL2). " + e.getMessage()
                    + ". Check TSV fields, sample sizes, identifiers and options. Use a new directory. See binchicken --help.");
            return 2;
        }
    }
}
