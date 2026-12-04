/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

final class SeqMinerTssCli {
    static final String REFERENCE_SHA = "750283906cab0a9ae8e0f07834b6caae4e592c1cfbf236a1cd3910789ea7d534";
    static final String HELP = """
            seqminer-tss --ids ids.txt[.gz] --reference refGene_mm9_TSS.bed --out NEW_DIR
                         [--id-type gene|transcript]
            Supply one exact identifier per line without a header. Gene symbols are the default.
            The BED6 output retains every matching historical mm9 TSS, in query then reference order.
            See docs/seqminer-tss.md for the reference download and unmatched-ID report.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args, Set.of("ids", "reference", "out", "id-type"));
            Path ids = Path.of(required(opts, "ids"));
            Path reference = Path.of(required(opts, "reference"));
            required(opts, "out");
            String mode = opts.getOrDefault("id-type", "gene");
            int key = switch (mode) {
                case "gene" -> 4;
                case "transcript" -> 3;
                default -> throw new IllegalArgumentException("--id-type must be gene or transcript");
            };
            if (!Files.isRegularFile(reference)) {
                err.println("SKIPPED. Restore the original mm9 refGene TSS file listed in docs/seqminer-tss.md and supply --reference.");
                return 3;
            }
            transaction(opts, "seqminer-tss", (directory, manifest) -> {
                if (!hash(reference).equals(REFERENCE_SHA))
                    throw new IOException("Reference checksum differs. Restore the original unmodified mm9 file listed in docs/seqminer-tss.md.");
                String idsHash = hash(ids);
                var byId = new HashMap<String, List<String[]>>();
                try (var in = Files.newBufferedReader(reference)) {
                    String line;
                    while ((line = in.readLine()) != null) {
                        String[] fields = line.split("\t", -1);
                        byId.computeIfAbsent(fields[key], ignored -> new ArrayList<>()).add(fields);
                    }
                }
                long inputCount = 0, unmatchedCount = 0, outputCount = 0;
                try (var in = textReader(ids);
                     var bed = Files.newBufferedWriter(directory.resolve("tss.bed"));
                     var mapping = Files.newBufferedWriter(directory.resolve("mapping.tsv"));
                     var missing = Files.newBufferedWriter(directory.resolve("unmatched.tsv"))) {
                    mapping.write("input_row\tquery_id\tchrom\tstart\tend\trefseq\tgene\tstrand\n");
                    missing.write("input_row\tquery_id\n");
                    String id;
                    while ((id = in.readLine()) != null) {
                        inputCount++;
                        if (id.isBlank() || !id.equals(id.strip()) || id.indexOf('\t') >= 0)
                            throw new IOException("Expected one exact identifier at input row " + inputCount);
                        var hits = byId.get(id);
                        if (hits == null) {
                            missing.write(inputCount + "\t" + id + "\n");
                            unmatchedCount++;
                            continue;
                        }
                        for (String[] f : hits) {
                            bed.write(String.join("\t", f[0], f[1], f[2], id, "0", f[5]) + "\n");
                            mapping.write(inputCount + "\t" + id + "\t" + String.join("\t", f) + "\n");
                            outputCount++;
                        }
                    }
                }
                if (inputCount == 0) throw new IOException("The identifier file is empty.");
                if (!idsHash.equals(hash(ids)) || !REFERENCE_SHA.equals(hash(reference)))
                    throw new IOException("An input changed during the join. Rerun with stable input files.");
                manifest.put("input_sha256", Map.of("ids", idsHash, "reference", REFERENCE_SHA));
                manifest.put("input_rows", inputCount);
                manifest.put("unmatched_rows", unmatchedCount);
                manifest.put("matched_rows", inputCount - unmatchedCount);
                manifest.put("bed_records", outputCount);
                if (unmatchedCount > 0) {
                    String message = "WARNING. " + unmatchedCount + " of " + inputCount
                            + " input rows have no exact match. Review unmatched.tsv, the identifier type and the annotation release before using tss.bed.\n";
                    Files.writeString(directory.resolve("WARNINGS.md"), message);
                    err.print(message);
                }
            });
            return 0;
        } catch (Exception e) {
            err.println("ERROR. " + e.getMessage());
            return 2;
        }
    }
}
