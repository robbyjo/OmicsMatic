/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import jdistlib.Normal;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Observed and permutation statistics for the original isoTWAS 1.0.0 burdenTest. */
final class IsoTwasBurden {
    static final String RESULT_HEADER = "Gene\tFeature\tZ\tP\tpermute.P\ttopSNP\ttopSNP.P";
    static final String STATUS_HEADER = "Feature\tstatus";
    private IsoTwasBurden() {}
    private record Match(String snp, double weight, double z) {}

    static List<String> run(IsoTwasInputs.Data data, IsoTwasInputs.Ld ld, IsoTwasCli.Settings opt, Path output)
            throws IOException {
        var random = new MrPressoRandom(opt.seed(), MrPressoRandom.Sampling.REJECTION);
        var warnings = new ArrayList<String>();
        try (BufferedWriter results = Files.newBufferedWriter(output.resolve("results.tsv"));
             BufferedWriter states = Files.newBufferedWriter(output.resolve("status.tsv"))) {
            write(results, RESULT_HEADER);
            write(states, STATUS_HEADER);
            for (var entry : data.features().entrySet()) {
                String feature = entry.getKey();
                var rows = entry.getValue();
                double r2 = rows.get(0).r2();
                if (Double.isNaN(r2)) throw new IOException("Missing initial model R2 for " + feature);
                if (r2 <= opt.r2Cutoff()) {
                    status(states, feature, "below_R2_cutoff");
                    continue;
                }
                var matched = new ArrayList<Match>();
                int inconsistent = 0;
                for (var model : rows) {
                    var observed = data.associations().get(model.snp());
                    if (observed == null) continue;
                    var gwas = observed.get(0);
                    if (IsoTwasInputs.missing(model.a1()) || IsoTwasInputs.missing(gwas.a1())) {
                        throw new IOException("Missing first allele for a matched SNP in " + feature);
                    }
                    boolean same = gwas.a1().equals(model.a1());
                    if (IsoTwasInputs.missing(gwas.a2()) || IsoTwasInputs.missing(model.a2()) ||
                          !(same && gwas.a2().equals(model.a2()) ||
                          gwas.a1().equals(model.a2()) && gwas.a2().equals(model.a1()))) inconsistent++;
                    matched.add(new Match(model.snp(), model.weight(), same ? gwas.z() : -gwas.z()));
                }
                if (matched.isEmpty()) {
                    status(states, feature, "no_matching_SNPs");
                    continue;
                }
                if (inconsistent != 0) warnings.add(feature + ": " + inconsistent +
                        " joined allele pairs differ from both exact orientations. The original first-allele sign rule was applied. Verify strand, alleles and genome build.");
                matched.sort((a, b) -> Arrays.compareUnsigned(a.snp.getBytes(StandardCharsets.UTF_8), b.snp.getBytes(StandardCharsets.UTF_8)));
                calculate(feature, matched, ld, opt, random, results);
                status(states, feature, "tested");
            }
        }
        return warnings;
    }

    private static void calculate(String feature, List<Match> rows, IsoTwasInputs.Ld ld,
                                  IsoTwasCli.Settings opt, MrPressoRandom random, BufferedWriter output) throws IOException {
        int n = rows.size(), top = 0;
        double[] weights = new double[n], scores = new double[n];
        int[] rowIndex = new int[n], colIndex = new int[n];
        for (int i = 0; i < n; i++) {
            Match m = rows.get(i);
            Integer r = ld.rows().get(m.snp), c = ld.columns().get(m.snp);
            if (r == null || c == null) throw new IOException("Joined SNP is absent from named LD rows or columns: " + m.snp);
            rowIndex[i] = r; colIndex[i] = c;
            weights[i] = m.weight; scores[i] = m.z;
            if (Math.abs(scores[i]) > Math.abs(scores[top])) top = i;
        }
        double[][] columns = new double[n][n];
        for (int col = 0; col < n; col++) {
            for (int row = 0; row < n; row++) columns[col][row] = ld.values()[rowIndex[row]][colIndex[col]];
        }
        double variance = quadratic(weights, columns);
        double statistic = dot(weights, scores) / Math.sqrt(variance);
        double p = pvalue(statistic);
        if (Double.isNaN(p)) throw new IOException("Observed burden P is undefined for " + feature + ". Check Z, weights and named LD.");
        double permutation = 1;
        if (p <= opt.alpha()) {
            double original = variance > 0 ? statistic : 0;
            int above = 0;
            double[] shuffled = new double[n];
            for (int b = 0; b < opt.permutations(); b++) {
                if (n == 1) shuffled[0] = weights[0];
                else {
                    int[] order = random.sampleWithoutReplacement(n, n);
                    for (int i = 0; i < n; i++) shuffled[i] = weights[order[i]];
                }
                double v = quadratic(shuffled, columns);
                if (Double.isNaN(v)) throw new IOException("Permutation variance is undefined for " + feature);
                double test = v > 0 ? dot(shuffled, scores) / Math.sqrt(v) : 0;
                if (Double.isNaN(test)) throw new IOException("Permutation statistic is undefined for " + feature);
                if (Math.abs(test) > Math.abs(original)) above++;
            }
            permutation = (above + 1.0) / (opt.permutations() + 1.0);
        }
        write(output, String.join("\t", opt.gene(), feature, format(statistic), format(p), format(permutation),
                rows.get(top).snp, format(pvalue(scores[top]))));
    }

    private static double quadratic(double[] w, double[][] columns) {
        double total = 0;
        for (int j = 0; j < w.length; j++) total += dot(w, columns[j]) * w[j];
        return total;
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i] * b[i];
        return sum;
    }

    private static double pvalue(double z) { return 2 * Normal.cumulative(-Math.abs(z), 0, 1, true, false); }
    private static String format(double x) { return Double.isInfinite(x) ? (x > 0 ? "Inf" : "-Inf") : Double.toString(x); }
    static void write(BufferedWriter out, String line) throws IOException { out.write(line); out.write('\n'); }
    private static void status(BufferedWriter out, String feature, String state) throws IOException { write(out, feature + "\t" + state); }
}
