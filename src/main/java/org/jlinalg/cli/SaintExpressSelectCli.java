/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

final class SaintExpressSelectCli {
    private static final String HELP = """
            saintexpress select --list list.txt [--max-bfdr 0.05] --out NEW
            Read tab-separated results containing Bait, Prey and BFDR. Keep every row whose
            reported BFDR is at or below the threshold. The original order, columns and
            reported precision are preserved in selected.tsv. summary.tsv gives counts per bait.
            """;
    private SaintExpressSelectCli() {}
    private static final class Counts {
        long rows, selected, equal;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("list", "max-bfdr", "out"));
            return VariantScoreAnalysis.execute("SAINTexpress", "select", options, out, err, (dir, manifest, warnings) -> {
                Path list = Path.of(FollowupSupport.required(options, "list"));
                BigDecimal threshold = probability(options.getOrDefault("max-bfdr", "0.05"), "--max-bfdr");
                Map<String,Counts> byBait = new LinkedHashMap<>();
                manifest.put("list_sha256", FollowupSupport.hash(list));
                manifest.put("inclusive_max_reported_bfdr", threshold.toString());
                try (var in = FollowupSupport.textReader(list); var output = Files.newBufferedWriter(dir.resolve("selected.tsv"))) {
                    String header = in.readLine();
                    if (header == null) throw new IOException("Missing SAINTexpress result header");
                    List<String> fields = Arrays.asList(header.split("\t", -1));
                    if (!fields.containsAll(List.of("Bait","Prey","BFDR")) || new HashSet<>(fields).size() != fields.size())
                        throw new IOException("Expected unique column names including Bait, Prey and BFDR");
                    int bait = fields.indexOf("Bait"), prey = fields.indexOf("Prey"), bfdr = fields.indexOf("BFDR");
                    output.write(header + "\n");
                    for (String line; (line = in.readLine()) != null;) {
                        String[] row = line.split("\t", -1);
                        if (row.length != fields.size() || row[bait].isBlank() || row[prey].isBlank())
                            throw new IOException("Result row width or its Bait/Prey identifier is invalid");
                        var c = byBait.computeIfAbsent(row[bait], key -> new Counts());
                        int comparison = probability(row[bfdr], row[bait] + "/" + row[prey]).compareTo(threshold);
                        c.rows++;
                        if (comparison <= 0) {
                            c.selected++;
                            if (comparison == 0) c.equal++;
                            output.write(line + "\n");
                        }
                    }
                }
                try (var summary = Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
                    summary.write("Bait\trows\tselected\tat_threshold\n");
                    for (var pair : byBait.entrySet()) {
                        var c = pair.getValue();
                        summary.write(pair.getKey() + "\t" + c.rows + "\t" + c.selected + "\t" + c.equal + "\n");
                    }
                }
                manifest.put("input_rows", byBait.values().stream().mapToLong(c -> c.rows).sum());
                manifest.put("selected_rows", byBait.values().stream().mapToLong(c -> c.selected).sum());
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Use saintexpress select --help.");
            return 2;
        }
    }

    private static BigDecimal probability(String text, String field) throws IOException {
        try {
            BigDecimal value = new BigDecimal(text);
            if (value.signum() < 0 || value.compareTo(BigDecimal.ONE) > 0) throw new NumberFormatException();
            return value;
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a decimal probability between 0 and 1 at " + field);
        }
    }
}
