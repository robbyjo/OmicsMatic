/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import static org.jlinalg.cli.FinemapTables.fields;
import static org.jlinalg.cli.FinemapTables.probability;

/** Verify complete original posterior and set outputs before reporting any locus statistics. */
final class EcaviarResults {
    private static final String MARGINAL = "Causal_Post._Prob.";
    private static final String CLPP = "CLPP";

    static void summarize(Path dir, List<String> ids, int maxCausal, List<String> warnings) throws IOException {
        double[][] first = post(dir.resolve("ecaviar_1_post"), ids, MARGINAL, warnings);
        double[][] second = post(dir.resolve("ecaviar_2_post"), ids, MARGINAL, warnings);
        double[][] col = post(dir.resolve("ecaviar_col"), ids, CLPP, warnings);
        Set<String> allowed = new HashSet<>(ids);
        Set<String> set1 = readSet(dir.resolve("ecaviar_1_set"), allowed);
        Set<String> set2 = readSet(dir.resolve("ecaviar_2_set"), allowed);
        for (int study = 1; study <= 2; study++) {
            String[] hist = fields(Files.readString(dir.resolve("ecaviar_" + study + "_hist")));
            if (hist.length != maxCausal + 1) throw new IOException("Incomplete original configuration histogram.");
            double sum = 0;
            for (String entry : hist) sum += probability(entry);
            if (!near(sum, 1))
                warnings.add("Original study " + study + " causal-count histogram sums to " + sum
                        + ". The upstream values are preserved. Inspect ecaviar_" + study + "_hist before interpreting its mass.");
            if (Files.size(dir.resolve("ecaviar_" + study + ".log")) == 0)
                throw new IOException("Missing original study likelihood.");
        }
        double total = 0;
        double maximum = -1;
        for (int i = 0; i < ids.size(); i++) {
            double product = first[i][1] * second[i][1];
            total += product;
            if (!near(col[i][1], product)) throw new IOException("Original CLPP disagrees with its marginal product for " + ids.get(i));
            maximum = Math.max(maximum, col[i][1]);
        }
        if (!(total > 0)) throw new IOException("No positive CLPP. Original normalized sharing is undefined.");
        int overlap = 0;
        int ties = 0;
        try (var out = Files.newBufferedWriter(dir.resolve("locus-variants.tsv"))) {
            out.write("rsid\tgwas_set\tqtl_set\tshared_set\tclpp\tmaximum_clpp\n");
            for (int i = 0; i < ids.size(); i++) {
                String id = ids.get(i);
                if (!near(col[i][0], first[i][1] * second[i][1] / total))
                    throw new IOException("Original normalized sharing disagrees with CLPP for " + id);
                boolean g = set1.contains(id), q = set2.contains(id), atMax = col[i][1] == maximum;
                if (g && q) overlap++;
                if (atMax) ties++;
                out.write(id + "\t" + g + "\t" + q + "\t" + (g && q) + "\t" + col[i][1] + "\t" + atMax + "\n");
            }
        }
        Files.writeString(dir.resolve("locus-summary.tsv"),
                "variants\tgwas_set_size\tqtl_set_size\tshared_set_size\tmaximum_clpp\tvariants_at_maximum\n"
                + ids.size() + "\t" + set1.size() + "\t" + set2.size() + "\t" + overlap + "\t" + maximum + "\t" + ties + "\n");
    }

    // The source writes six significant digits and calculates sharing from the printed marginals.
    private static boolean near(double observed, double expected) {
        return Math.abs(observed - expected) <= 1e-5 * Math.abs(expected) + Double.MIN_VALUE;
    }

    private static double[][] post(Path path, List<String> ids, String label, List<String> warnings) throws IOException {
        double[][] values = new double[ids.size()][2];
        try (var in = Files.newBufferedReader(path)) {
            if (!Arrays.asList(fields(in.readLine())).equals(List.of("SNP_ID", "Prob_in_pCausalSet", label)))
                throw new IOException("Wrong original header in " + path.getFileName());
            for (int i = 0; i < ids.size(); i++) {
                String[] row = fields(in.readLine());
                if (row.length != 3 || !row[0].equals(ids.get(i))) throw new IOException("Original output variant order differs at " + ids.get(i));
                values[i][0] = probability(row[1]);
                values[i][1] = probability(row[2]);
            }
            if (in.readLine() != null) throw new IOException("Unexpected extra posterior rows in " + path.getFileName());
        }
        double normalized = 0;
        for (double[] row : values) normalized += row[0];
        if (!near(normalized, 1))
            warnings.add("The original " + path.getFileName() + " normalized column sums to " + normalized
                    + ". The upstream values are preserved. Inspect this column before interpreting it as normalized.");
        return values;
    }

    private static Set<String> readSet(Path file, Set<String> allowed) throws IOException {
        var result = new HashSet<String>();
        for (String line : Files.readAllLines(file)) {
            String id = line.trim();
            if (!allowed.contains(id) || !result.add(id)) throw new IOException("Unexpected or duplicate ID in causal set: " + id);
        }
        if (result.isEmpty()) throw new IOException("Empty original causal set in " + file.getFileName());
        return result;
    }

    private EcaviarResults() {}
}
