/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class FgbioAdjacencyCli {
    private FgbioAdjacencyCli() { }
    private static final String HELP = """
        fgbio group-native --input TAGGED.sam|bam [--min-map-q 30] [--edits 1] --out NEW_DIR
        Native fgbio 1.3.0 adjacency grouping for P137. The input must contain primary aligned
        reads with raw RX tags. Paired reads need mate MQ and MC. Writes MI-tagged output.bam
        and family-size-histogram.txt. SKIP3 or FAIL2 prints the corrective action.
        """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(args, Set.of("input","min-map-q","edits","out"));
            Path input = Path.of(FollowupSupport.required(options,"input"));
            int quality = FollowupSupport.integer(options,"min-map-q",30,0,255);
            int edits = FollowupSupport.integer(options,"edits",1,0,Integer.MAX_VALUE);
            int[] status = {0};
            FollowupSupport.externalTransaction(options, "fgbio-group-native", (stage, manifest) -> {
                manifest.put("upstream_version", "1.3.0");
                manifest.put("strategy", "adjacency");
                manifest.put("min_map_q", quality);
                manifest.put("edits", edits);
                Path work = Files.createDirectory(stage.resolve("work"));
                try {
                    if (!Files.isRegularFile(input) || !Files.isReadable(input)) throw new NoSuchFileException(input.toString());
                    String hash = FollowupSupport.hash(input);
                    manifest.put("input_sha256", hash);
                    FgbioAdjacency.run(input, work, quality, edits, manifest);
                    if (!hash.equals(FollowupSupport.hash(input))) throw new IOException("Input changed during grouping");
                    Files.move(work.resolve("output.bam"), stage.resolve("output.bam"));
                    Files.move(work.resolve("family-size-histogram.txt"), stage.resolve("family-size-histogram.txt"));
                    if (Long.valueOf(0).equals(manifest.get("molecular_families"))) {
                        String warning = "WARNING. No molecular families survived grouping. Review the input alignments, "
                                + "mate mapping qualities, PF flags and RX tags before continuing.\n";
                        Files.writeString(stage.resolve("WARNINGS.md"), warning);
                        err.print(warning);
                        manifest.put("analysis_status", "completed-with-warnings");
                    } else {
                        manifest.put("analysis_status", "completed");
                    }
                } catch (IOException | RuntimeException failure) {
                    boolean missing = failure instanceof NoSuchFileException || failure instanceof AccessDeniedException;
                    status[0] = missing ? 3 : 2;
                    String action = missing ? "Supply a readable aligned SAM or BAM file."
                            : "Check the aligned primary records, RX tags, mate MQ/MC tags, UMI lengths, and directory permissions.";
                    String warning = (missing ? "SKIP3. " : "FAIL2. ") + failure.getMessage()
                            + "\n" + action + " Rerun in a fresh output directory.\n";
                    Files.deleteIfExists(stage.resolve("output.bam"));
                    Files.deleteIfExists(stage.resolve("family-size-histogram.txt"));
                    Files.writeString(stage.resolve("WARNINGS.md"), warning);
                    manifest.put("analysis_status", missing ? "skipped" : "failed");
                    err.print(warning);
                } finally {
                    try (var files = Files.list(work)) {
                        for (Path file : files.toList()) Files.delete(file);
                    }
                    Files.delete(work);
                }
            });
            if (status[0] == 0) out.println("Wrote molecular groups and family sizes to " + options.get("out"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See fgbio group-native --help.");
            return 2;
        }
    }
}
