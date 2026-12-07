/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Separate the publication release's unconditional combined rows from tests that actually ran. */
final class MetaSaigeResults {
    static final String HEADER = "CHR\tGENE\tGroup\tPval\tMAC\t#Rare Variants\t#Ultra Rare Variants\tP-value of Collapsed Ultra Rare";
    private MetaSaigeResults() {}

    private static final class Gene {
        final Map<String,Boolean> observed = new HashMap<>();
        boolean complete;
    }

    static void inspect(Path stage, String chr, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path original = stage.resolve("upstream-results.tsv");
        if (!Files.isRegularFile(original)) throw new IOException("The original release did not produce a result table");
        Set<String> requested = new HashSet<>(Files.readAllLines(stage.resolve("requested-masks.txt")));
        Map<String,Gene> genes = new LinkedHashMap<>();
        for (String name : Files.readAllLines(stage.resolve("requested-genes.txt"))) genes.put(name, new Gene());
        try (var reader = Files.newBufferedReader(original)) {
            if (!HEADER.equals(reader.readLine())) throw new IOException("Unexpected original result header");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (f.length != 8 || !f[0].equals(chr) || !genes.containsKey(f[1]) ||
                        !(requested.contains(f[2]) || f[2].equals("Cauchy")))
                    throw new IOException("Unexpected chromosome, gene, group or width in upstream-results.tsv");
                boolean valid = probability(f[3]);
                if (!f[2].equals("Cauchy"))
                    valid &= Double.isFinite(numeric(f[4])) && numeric(f[4]) > 0 && count(f[5]) && numeric(f[5]) > 0
                            && count(f[6]) && numeric(f[6]) <= numeric(f[5]);
                if (genes.get(f[1]).observed.putIfAbsent(f[2], valid) != null)
                    throw new IOException("Original release returned duplicate rows for " + f[1] + "/" + f[2]);
            }
        }
        long masks = 0;
        int complete = 0;
        try (var report = Files.newBufferedWriter(stage.resolve("mask-coverage.tsv"))) {
            report.write("gene\texpected_masks\treportable_masks\tcombined_reportable\tmissing_or_invalid_masks\n");
            for (var entry : genes.entrySet()) {
                Gene gene = entry.getValue();
                List<String> absent = requested.stream().filter(k -> !Boolean.TRUE.equals(gene.observed.get(k))).sorted().toList();
                int passed = requested.size() - absent.size();
                masks += passed;
                gene.complete = passed > 0 && absent.isEmpty() && Boolean.TRUE.equals(gene.observed.get("Cauchy"));
                if (gene.complete) complete++;
                report.write(entry.getKey() + "\t" + requested.size() + "\t" + passed + "\t" + gene.complete + "\t" + String.join(",", absent) + "\n");
            }
        }
        manifest.put("requested_genes", genes.size());
        manifest.put("genes_with_complete_tests", complete);
        manifest.put("reportable_mask_rows", masks);
        if (masks == 0) throw new IOException("No requested mask produced a reportable association. The release can emit Cauchy=0.5 after all mask tests fail. Inspect upstream-results.tsv, mask-coverage.tsv and runtime.log");
        if (complete == genes.size()) {
            Files.move(original, stage.resolve("results.tsv"));
            return;
        }
        warnings.add((genes.size() - complete) + " of " + genes.size() + " genes lack a complete set of reportable tests. See mask-coverage.tsv and runtime.log. results.tsv contains observed valid masks and complete combined tests; upstream-results.tsv retains every original row.");
        try (var reader = Files.newBufferedReader(original); var out = Files.newBufferedWriter(stage.resolve("results.tsv"))) {
            out.write(reader.readLine() + "\n");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                Gene gene = genes.get(fields[1]);
                boolean keep = fields[2].equals("Cauchy") ? gene.complete : gene.observed.get(fields[2]);
                if (keep) out.write(line + "\n");
            }
        }
    }

    private static double numeric(String value) {
        try { return Double.parseDouble(value); }
        catch (NumberFormatException invalid) { return Double.NaN; }
    }
    private static boolean probability(String value) {
        double n = numeric(value);
        return n >= 0 && n <= 1;
    }
    private static boolean count(String value) {
        double n = numeric(value);
        return Double.isFinite(n) && n >= 0 && n == Math.rint(n);
    }
}
