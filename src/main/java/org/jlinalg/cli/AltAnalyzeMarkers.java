/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import static org.jlinalg.cli.AltAnalyzeCli.id;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Positive replicate templates and symbol-level ranking for normalized complete data. */
final class AltAnalyzeMarkers {
    private AltAnalyzeMarkers() {}
    private record Marker(String gene, String symbol, double rho, double p) {}
    private static final Comparator<Marker> ORDER = Comparator.comparingDouble(Marker::rho)
            .thenComparingDouble(Marker::p).thenComparing(Marker::gene).thenComparing(Marker::symbol).reversed();

    static void run(Map<String,String> opts, Path expression, Path groups, Path dir,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        int top = FollowupSupport.integer(opts, "top", 60, 1, 10000);
        int pcs = FollowupSupport.integer(opts, "pcs", 3, 0, 100);
        boolean zscore = FollowupSupport.bool(opts, "zscore", true);
        Map<String,String> labels = new LinkedHashMap<>();
        try (var t = open(groups, "sample", "group")) {
            for (var r : t) {
                String sample = id(r, "sample");
                if (labels.put(sample, id(r, "group")) != null) throw new IOException("Duplicate sample " + sample);
            }
        }
        if (labels.size() < 3 || new HashSet<>(labels.values()).size() < 2)
            throw new IOException("Supply at least three samples in two or more distinct groups");
        Map<String,double[]> templates = new LinkedHashMap<>();
        Map<String,Map<String,Marker>> winners = new LinkedHashMap<>();
        Set<String> genes = new HashSet<>();
        int constant = 0;
        List<String> samples;
        try (var t = open(expression, "gene", "symbol");
             var all = output(dir,"correlations.tsv","gene","symbol","group","rho","p","status")) {
            var header = t.getHeaderNames();
            samples = header.subList(2, header.size());
            if (!header.subList(0,2).equals(List.of("gene","symbol")) || !labels.keySet().equals(new HashSet<>(samples)))
                throw new IOException("Start with gene and symbol, then use every sample from --groups exactly once");
            for (int i = 0; i < samples.size(); i++) {
                String group = labels.get(samples.get(i));
                templates.computeIfAbsent(group, k -> new double[samples.size()])[i] = 1;
                winners.computeIfAbsent(group, k -> new HashMap<>());
            }
            for (var r : t) {
                String gene = id(r, "gene"), symbol = id(r, "symbol");
                if (!genes.add(gene)) throw new IOException("Duplicate gene " + gene);
                double[] x = values(r, samples);
                boolean flat = Arrays.stream(x).allMatch(v -> v == x[0]);
                if (flat) constant++;
                for (var e : templates.entrySet()) {
                    String group = e.getKey();
                    if (flat) {
                        all.printRecord(gene, symbol, group, "NA", "NA", "constant");
                        continue;
                    }
                    var fit = Gepia2Pearson.test(x, e.getValue());
                    if (!Double.isFinite(fit.r()) || !Double.isFinite(fit.p()))
                        throw new IOException("Undefined Pearson result for " + gene + ". Check the scale of log2 values");
                    all.printRecord(gene, symbol, group, fit.r(), fit.p(), "ok");
                    if (fit.p() < 1) winners.get(group).merge(symbol, new Marker(gene,symbol,fit.r(),fit.p()),
                            (a,b) -> ORDER.compare(a,b) <= 0 ? a : b);
                }
            }
        }
        if (genes.isEmpty()) throw new IOException("Supply at least one expression row");
        if (constant > 0) warnings.add("WARNING. Excluded " + constant + " constant genes. See correlations.tsv.");
        Set<String> selected = new LinkedHashSet<>();
        try (var table = output(dir,"markers.tsv","group","rank","gene","symbol","rho","p")) {
            for (var e : winners.entrySet()) {
                int rank = 0, passed = 0;
                for (var marker : e.getValue().values().stream().sorted(ORDER).limit(top).toList()) {
                    rank++;
                    if (marker.rho > .01 && marker.p < .1) {
                        table.printRecord(e.getKey(), rank, marker.gene, marker.symbol, marker.rho, marker.p);
                        selected.add(marker.gene);
                        passed++;
                    }
                }
                if (passed == 0) warnings.add("WARNING. No passing markers for " + e.getKey() + ". Inspect correlations.tsv.");
            }
        }
        manifest.put("source", "AltAnalyze 2.1.4.4 replicate template, correlateAll");
        manifest.put("top", top);
        manifest.put("genes", genes.size());
        manifest.put("samples", samples.size());
        manifest.put("groups", templates.size());
        manifest.put("markers", selected.size());
        manifest.put("zscore", zscore);
        manifest.put("pcs_requested", pcs);
        int count = 0;
        if (!selected.isEmpty()) {
            var matrix = new ArrayList<double[]>();
            try (var t = open(expression,"gene","symbol");
                 var subset = output(dir,"selected.tsv",t.getHeaderNames().toArray(String[]::new))) {
                for (var r : t) if (selected.contains(id(r,"gene"))) {
                    subset.printRecord(r.toList().toArray());
                    if (pcs > 0) matrix.add(values(r, samples));
                }
            }
            if (pcs > 0) count = pca(dir, samples, labels, matrix, pcs, zscore);
        }
        if (count < pcs) warnings.add("WARNING. Reported " + count + " of " + pcs
                + " requested PCs. Check the number and rank of selected rows.");
        manifest.put("pcs_reported", count);
    }

    private static double[] values(CSVRecord r, List<String> samples) throws IOException {
        double[] result = new double[samples.size()];
        for (int i = 0; i < result.length; i++) result[i] = number(field(r,samples.get(i)), samples.get(i));
        return result;
    }

    private static int pca(Path dir, List<String> samples, Map<String,String> labels,
                           List<double[]> matrix, int requested, boolean zscore) throws IOException {
        // A common positive divisor (matrix.std in AltAnalyze) cancels from Vt and s² / sum(s²).
        if (zscore) for (double[] row : matrix) {
            double mean = Arrays.stream(row).average().orElseThrow();
            double sd = Math.sqrt(Arrays.stream(row).map(x -> (x - mean) * (x - mean)).average().orElseThrow());
            if (!(sd > 0 && Double.isFinite(sd))) throw new IOException("Check selected expression scale before z-scoring");
            for (int i = 0; i < row.length; i++) row[i] = (row[i] - mean) / sd;
        }
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(matrix.toArray(double[][]::new), false));
        int k = Math.min(requested, svd.getRank());
        var vt = svd.getVT();
        double[] s = svd.getSingularValues();
        double total = Arrays.stream(s).map(v -> v * v).sum();
        if (!(total > 0 && Double.isFinite(total))) throw new IOException("Check the scale of selected rows for PCA");
        try (var scores = output(dir,"pca.tsv","sample","group","component","coordinate");
             var fractions = output(dir,"fractions.tsv","component","fraction")) {
            for (int j = 0; j < k; j++) {
                String pc = "PC" + (j + 1);
                fractions.printRecord(pc, s[j] * s[j] / total);
                for (int i = 0; i < samples.size(); i++) {
                    String sample = samples.get(i);
                    scores.printRecord(sample, labels.get(sample), pc, vt.getEntry(j,i));
                }
            }
        }
        return k;
    }
}
