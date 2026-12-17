/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;
import jdistlib.ChiSquare;
import jdistlib.T;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Summary comparisons for already paired numerical model results. */
final class PairedModelTests {
    private PairedModelTests() {}

    record Likelihood(double statistic, int df, double p) {}
    private record Pair(double reference, double alternative) {}
    private record Correlation(String stratum, int n, double r, double p) {}

    /** The df arguments count fitted parameters in nested models on the same observations. */
    static Likelihood likelihood(double reducedLogLik, int reducedDf, double fullLogLik, int fullDf)
            throws IOException {
        if (reducedDf < 1 || fullDf <= reducedDf)
            throw new IOException("Supply positive parameter counts with more parameters in the full model");
        if (!Double.isFinite(reducedLogLik) || !Double.isFinite(fullLogLik) || fullLogLik < reducedLogLik)
            throw new IOException("Check nested fits. Both log likelihoods must be finite and the full fit cannot be worse");
        int df = fullDf - reducedDf;
        double statistic = 2 * (fullLogLik - reducedLogLik);
        if (!Double.isFinite(statistic)) throw new IOException("Likelihood ratio statistic overflow");
        double p = ChiSquare.cumulative(statistic, df, false, false);
        if (!(p >= 0 && p <= 1)) throw new IOException("Could not resolve the chi-square upper tail");
        return new Likelihood(statistic, df, p);
    }

    static void correlate(Path input, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var groups = new LinkedHashMap<String, Map<String,Pair>>();
        int rows = 0;
        try (var table = open(input, "id", "reference_p", "alternative_p")) {
            boolean stratified = table.getHeaderNames().contains("stratum");
            for (var row : table) {
                String id = field(row, "id");
                String stratum = stratified ? field(row, "stratum") : "all";
                var group = groups.computeIfAbsent(stratum, key -> new LinkedHashMap<>());
                var values = new Pair(probability(row, "reference_p"), probability(row, "alternative_p"));
                if (group.putIfAbsent(id, values) != null)
                    throw new IOException("Duplicate id within stratum at row " + row.getRecordNumber()
                            + ". Supply one matched pair per id in each stratum");
                rows++;
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        }
        if (groups.isEmpty()) throw new IOException("Supply at least three matched pairs per stratum");
        var results = new ArrayList<Correlation>();
        for (var entry : groups.entrySet()) results.add(correlation(entry.getKey(), entry.getValue()));
        try (var out = output(dir, "correlation.tsv", "stratum", "n", "pearson_r", "p")) {
            for (var result : results)
                out.printRecord(result.stratum(), result.n(), result.r(), result.p());
        }
        meta.put("input_rows", rows);
        meta.put("strata", results.size());
        warnings.add("Preselect the intended matched pairs before running. Every supplied pair contributes to its stratum.");
        warnings.add("Pearson correlation measures association. It cannot establish calibration or agreement. "
                + "The two-sided t test assumes independent pairs within each stratum.");
    }

    private static double probability(CSVRecord row, String column) throws IOException {
        String where = column + " at row " + row.getRecordNumber();
        String text = field(row, column);
        try {
            BigDecimal exact = new BigDecimal(text);
            double value = exact.doubleValue();
            if (exact.signum() < 0 || exact.compareTo(BigDecimal.ONE) > 0)
                throw new IOException("Expected a probability in [0,1] for " + where);
            if (value == 0 && exact.signum() != 0)
                throw new IOException("Probability underflows double precision for " + where);
            return value;
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a decimal probability for " + where, ex);
        }
    }

    private static Correlation correlation(String name, Map<String,Pair> pairs) throws IOException {
        int n = pairs.size();
        if (n < 3) throw new IOException("Supply at least three matched pairs in stratum " + name);
        double[] x = pairs.values().stream().mapToDouble(Pair::reference).toArray();
        double[] y = pairs.values().stream().mapToDouble(Pair::alternative).toArray();
        center(x, name, "reference_p");
        center(y, name, "alternative_p");
        double r = dot(x, y) / Math.sqrt(dot(x, x) * dot(y, y));
        if (!Double.isFinite(r) || Math.abs(r) > 1 + 8 * Math.ulp(1.0))
            throw new IOException("Could not resolve Pearson correlation in stratum " + name);
        r = Math.max(-1, Math.min(1, r));
        double p = 0;
        if (Math.abs(r) < 1) {
            double t = Math.abs(r) * Math.sqrt((n - 2.0) / ((1 - r) * (1 + r)));
            p = 2 * T.cumulative(t, n - 2, false, false);
        }
        if (!(p >= 0 && p <= 1)) throw new IOException("Could not resolve the t tail in stratum " + name);
        return new Correlation(name, n, r, p);
    }

    // Pearson r is invariant under positive affine rescaling. Scale before
    // centering so products of very small nonzero probabilities do not underflow.
    private static void center(double[] values, String stratum, String column) throws IOException {
        var summary = Arrays.stream(values).summaryStatistics();
        double min = summary.getMin(), width = summary.getMax() - min;
        if (!(width > 0)) throw new IOException("Supply varying " + column + " values in stratum " + stratum);
        for (int i = 0; i < values.length; i++) values[i] = (values[i] - min) / width;
        double mean = Arrays.stream(values).sum() / values.length;
        for (int i = 0; i < values.length; i++) values[i] -= mean;
    }

    private static double dot(double[] x, double[] y) {
        return IntStream.range(0, x.length).mapToDouble(i -> x[i] * y[i]).sum();
    }
}
