/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Effective cis test count from ordered dosage rows, following tensorQTL compute_tests. */
final class StudyEigenMt {
    private StudyEigenMt() {}

    record Window(double shrinkage, int tests, double variance) {}

    static Window calculate(List<double[]> centered, double fraction) {
        int m = centered.size(), n = centered.get(0).length;
        if (m == 1) return new Window(0, 1, 1);
        double[][] cov = new double[m][m];
        double trace = 0, norm = 0, fourth = 0;
        // The squared L2 norm per sample gives the fourth-moment sum without a second matrix.
        for (int k = 0; k < n; k++) {
            double sum = 0;
            for (double[] row : centered) sum += row[k] * row[k];
            fourth += sum * sum;
        }
        for (int j = 0; j < m; j++) {
            double[] x = centered.get(j);
            for (int i = 0; i <= j; i++) {
                double[] y = centered.get(i);
                double dot = 0;
                for (int k = 0; k < n; k++) dot += x[k] * y[k];
                double c = dot / n;
                cov[j][i] = cov[i][j] = c;
                norm += (i == j ? 1 : 2) * c * c;
            }
            trace += cov[j][j];
        }
        double mu = trace / m;
        double delta = norm - trace * mu;
        double beta = (fourth / n - norm) / n;
        double alpha = delta <= 0 ? 0 : Math.min(1, Math.max(0, beta / delta));
        for (int j = 0; j < m; j++) cov[j][j] = (1 - alpha) * cov[j][j] + alpha * mu;
        for (int j = 0; j < m; j++)
            for (int i = 0; i < j; i++)
                cov[j][i] = cov[i][j] = (1 - alpha) * cov[j][i] / Math.sqrt(cov[i][i] * cov[j][j]);
        for (int j = 0; j < m; j++) cov[j][j] = 1;
        double[] ev = new EigenDecomposition(MatrixUtils.createRealMatrix(cov)).getRealEigenvalues();
        Arrays.sort(ev);
        double explained = 0;
        int tests = 0;
        while (tests < m && explained < m * fraction)
            explained += Math.max(0, ev[m - ++tests]);
        return new Window(alpha, tests, explained / m);
    }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        int size = positive(opts.getOrDefault("window", "200"), "window");
        double fraction = number(opts.getOrDefault("variance", "0.99"), "variance");
        if (!(fraction > 0 && fraction <= 1)) throw new IOException("Require 0 < --variance <= 1");
        Set<String> seen = new HashSet<>();
        var block = new ArrayList<double[]>();
        int samples, count = 0, tests = 0;
        try (var table = open(path, "variant");
             var windows = Files.newBufferedWriter(dir.resolve("windows.tsv"))) {
            var header = table.getHeaderNames();
            samples = header.size() - 1;
            if (samples < 2 || !header.get(0).equals("variant"))
                throw new IOException("Supply variant first, then at least two sample columns");
            windows.write("first_row\tlast_row\tvariants\tshrinkage\teffective_tests\tvariance_explained\n");
            var iterator = table.iterator();
            while (iterator.hasNext()) {
                var row = iterator.next();
                if (!row.isConsistent()) throw new IOException("Incomplete dosage row " + row.getRecordNumber());
                String id = field(row, "variant");
                if (!seen.add(id)) throw new IOException("Repeated variant " + id);
                double[] values = new double[samples];
                boolean varies = false;
                double sum = 0;
                for (int i = 0; i < samples; i++) {
                    double x = number(row.get(i + 1), header.get(i + 1));
                    if (!(x >= 0 && x <= 2)) throw new IOException("Supply complete diploid dosages in [0,2] at " + id);
                    values[i] = x;
                    sum += x;
                    varies |= x != values[0];
                }
                if (!varies) throw new IOException("Remove invariant variant before testing: " + id);
                for (int i = 0; i < samples; i++) values[i] -= sum / samples;
                count++;
                block.add(values);
                if (block.size() == size || !iterator.hasNext()) {
                    Window w = calculate(block, fraction);
                    tests += w.tests();
                    windows.write((count - block.size() + 1) + "\t" + count + "\t" + block.size() + "\t"
                            + w.shrinkage() + "\t" + w.tests() + "\t" + w.variance() + "\n");
                    block.clear();
                }
            }
        }
        if (count == 0) throw new IOException("Supply one or more retained variants for this cis region");
        manifest.put("variant_window", size);
        manifest.put("variance_threshold", fraction);
        Files.writeString(dir.resolve("results.tsv"), "variants\tsamples\teffective_tests\n" + count + "\t" + samples + "\t" + tests + "\n");
    }

    private record Lead(String variant, double p, int tests) {
        double corrected() { return Math.min(1, p * tests); }
    }

    /** One minimum per gene, then BH over all input genes including nonsignificant ones. */
    static void adjust(Path path, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var best = new LinkedHashMap<String,Lead>();
        var seen = new HashMap<String,Set<String>>();
        var tied = new HashSet<String>();
        try (var table = open(path,"gene","variant","nominal_p","effective_tests")) {
            for (var row : table) {
                String gene = field(row,"gene"), id = field(row,"variant");
                if (!seen.computeIfAbsent(gene,k -> new HashSet<>()).add(id))
                    throw new IOException("Repeated gene and variant pair at row " + row.getRecordNumber());
                double p = number(field(row,"nominal_p"),"nominal_p");
                int count = positive(field(row,"effective_tests"), "effective_tests");
                if (p < 0 || p > 1) throw new IOException("Expected nominal P values in [0,1]");
                var hit = new Lead(id,p,count);
                var prev = best.get(gene);
                if (prev != null && prev.tests() != count)
                    throw new IOException("Different effective counts supplied for " + gene);
                if (prev == null || p < prev.p()) {
                    best.put(gene,hit);
                    tied.remove(gene);
                } else if (p == prev.p()) tied.add(gene);
            }
        }
        if (best.isEmpty()) throw new IOException("Supply the complete set of tested genes");
        if (!tied.isEmpty()) warnings.add("Tied minimum nominal P values for " + tied.size()
                + " genes. The first minimum in input order is reported.");
        var ordered = new ArrayList<>(best.keySet());
        ordered.sort(Comparator.comparingDouble(gene -> best.get(gene).corrected()));
        double[] q = new double[ordered.size()];
        double running = 1;
        for (int i = q.length - 1; i >= 0; i--) {
            double corrected = best.get(ordered.get(i)).corrected();
            running = Math.min(running, corrected * q.length / (i+1));
            q[i] = running;
        }
        manifest.put("genes", q.length);
        try (var writer = Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            writer.write("gene\tvariant\tnominal_p\teffective_tests\temt_p\tbh_p\n");
            for (int i = 0; i < q.length; i++) {
                String gene = ordered.get(i);
                Lead hit = best.get(gene);
                if (gene.matches("(?s).*[\t\r\n].*") || hit.variant().matches("(?s).*[\t\r\n].*"))
                    throw new IOException("Use single-line identifiers without tabs");
                writer.write(gene + "\t" + hit.variant() + "\t" + hit.p() + "\t"
                        + hit.tests() + "\t" + hit.corrected() + "\t" + q[i] + "\n");
            }
        }
    }
}
