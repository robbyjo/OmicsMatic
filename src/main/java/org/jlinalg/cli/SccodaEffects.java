/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.omics.CellexStatistics;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;

import static org.jlinalg.cli.DelimitedData.parse;

/** Posterior summaries from scCODA 0.1.9 CAResult.complete_alpha_df / complete_beta_df. */
final class SccodaEffects {
    record Stats(String covariate, String type, double intercept, double inclusion, double nonzero, double sampleTotal) {}
    record Effect(Stats input, double parameter, boolean credible, double baseline, double expected, double logFold) {}
    record Threshold(double applied, double candidate, double estimatedFdr, boolean fallback) {}
    record Result(List<Effect> effects, Threshold threshold, int draws, int nonfiniteDraws) {}
    private record Loaded(List<Stats> rows, int draws, int nonfiniteDraws) {}
    private static final List<String> FULL = List.of("covariate","cell_type","intercept","inclusion_probability","mean_nonzero","mean_sample_total");
    private static final List<String> SKELETON = List.of("covariate","cell_type","intercept","mean_sample_total");

    private SccodaEffects() { }

    static Result calculate(Path stats, Path draws, double target, String reference) throws IOException {
        if (target < 0 || target > 1) throw new IOException("The expected FDR must be in [0, 1].");
        Loaded data = load(stats, draws);
        List<Stats> rows = data.rows;
        var byCondition = new LinkedHashMap<String,List<Stats>>();
        for (Stats input : rows) byCondition.computeIfAbsent(input.covariate, ignored -> new ArrayList<>()).add(input);
        List<Stats> first = byCondition.values().iterator().next();
        List<String> types = first.stream().map(Stats::type).toList();
        if (new HashSet<>(types).size() != types.size()) throw new IOException("Duplicate cell type within the first covariate.");
        if (reference != null && !types.contains(reference)) throw new IOException("The supplied reference cell type is absent from the input axis.");
        Threshold threshold = threshold(rows.stream().mapToDouble(Stats::inclusion).toArray(), target);
        double[] alpha = first.stream().mapToDouble(Stats::intercept).toArray();
        double total = first.get(0).sampleTotal;
        double[] baseline = expectedCounts(alpha, total);
        var effects = new ArrayList<Effect>();
        for (List<Stats> condition : byCondition.values()) {
            if (!condition.stream().map(Stats::type).toList().equals(types)) throw new IOException(
                    "Each covariate must supply all cell types exactly once in the original cell-type order.");
            double[] selected = new double[types.size()], shift = new double[types.size()];
            for (int i = 0; i < types.size(); i++) {
                Stats z = condition.get(i);
                if (Double.compare(z.intercept,alpha[i]) != 0 || Double.compare(z.sampleTotal,total) != 0)
                    throw new IOException("Intercepts and the observed mean sample total must agree across the product table.");
                if (z.type.equals(reference) && (z.inclusion != 0 || z.nonzero != 0))
                    throw new IOException("The supplied reference cell type must have a zero inclusion probability and mean nonzero effect.");
                selected[i] = z.inclusion >= threshold.applied ? z.nonzero : 0.0;
                shift[i] = alpha[i] + selected[i];
            }
            double[] changed = expectedCounts(shift, total);
            for (int i = 0; i < types.size(); i++) {
                effects.add(new Effect(condition.get(i),selected[i],selected[i] != 0,baseline[i],changed[i],
                        Math.log(changed[i]/baseline[i])/Math.log(2)));
            }
        }
        return new Result(List.copyOf(effects),threshold,data.draws,data.nonfiniteDraws);
    }

    static Threshold threshold(double[] values, double alpha) {
        double[] sorted = Arrays.stream(values).filter(x -> x > 0).sorted().toArray();
        double[] errors = new double[sorted.length];
        for (int i = 0; i < sorted.length; i++) errors[i] = 1.0 - sorted[sorted.length-1-i];
        // Original iterates unique thresholds ascending after sorting inclusions descending.
        for (int lower = 0; lower < sorted.length;) {
            double candidate = sorted[lower];
            int retained = sorted.length-lower;
            double estimated = CellexStatistics.numpySum(Arrays.copyOf(errors,retained),false) / retained;
            if (estimated < alpha) return new Threshold(Math.floor(candidate*1000.0)/1000.0,candidate,estimated,false);
            do { lower++; } while (lower < sorted.length && sorted[lower] == candidate);
        }
        return new Threshold(1,Double.NaN,0,true);
    }

    private static double[] expectedCounts(double[] logWeights, double total) {
        double[] x = Arrays.stream(logWeights).map(Math::exp).toArray();
        // np.sum on a Pandas Series skips NaNs; the affected element remains NaN during normalization.
        double sum = CellexStatistics.numpySum(Arrays.stream(x).map(v -> Double.isNaN(v) ? 0 : v).toArray(),false);
        for (int k = 0; k < x.length; k++) x[k] = x[k]/sum*total;
        return x;
    }

    private static Loaded load(Path stats, Path draws) throws IOException {
        var rows = new ArrayList<Stats>();
        boolean full;
        try (var file = VisiumInputs.reader(stats)) {
            String header = file.readLine();
            if (header == null) throw new IOException("Missing effect-statistics header.");
            List<String> columns = parse(header,'\t',1,stats);
            full = columns.equals(FULL);
            if (!full && !(draws != null && columns.equals(SKELETON)))
                throw new IOException("Use the effect-statistics.tsv header from sccoda fit; the four-column form requires --beta-draws.");
            String line;
            String lastCondition = null;
            var encountered = new HashSet<String>();
            for (int n = 2; (line=file.readLine()) != null; n++) {
                List<String> fields = parse(line,'\t',n,stats);
                if (fields.size() != columns.size() || fields.get(0).isBlank() || fields.get(1).isBlank())
                    throw new IOException("Invalid statistics row " + n + ". Check the covariate and cell-type labels.");
                String condition = fields.get(0);
                if (!condition.equals(lastCondition) && !encountered.add(condition))
                    throw new IOException("Covariate rows must be contiguous: " + condition);
                lastCondition = condition;
                double total = number(fields.get(fields.size()-1));
                if (!Double.isFinite(total) || total < 0) throw new IOException("Mean sample total must be finite and nonnegative.");
                double prob = full ? number(fields.get(3)) : Double.NaN;
                if (prob < 0 || prob > 1) throw new IOException("Inclusion probabilities must be in [0, 1].");
                double nonzero = full ? number(fields.get(4)) : Double.NaN;
                if (prob == 0 && nonzero != 0) throw new IOException("A zero inclusion probability requires zero mean_nonzero.");
                rows.add(new Stats(condition,fields.get(1),number(fields.get(2)),prob,nonzero,total));
            }
        }
        if (rows.isEmpty()) throw new IOException("Provide a complete nonempty covariate by cell-type product.");
        if (draws == null) return new Loaded(rows,0,0);
        int nonfinite = 0;
        try (var file = VisiumInputs.reader(draws)) {
            String line = file.readLine();
            if (line == null) throw new IOException("Missing beta draw header.");
            List<String> columns = parse(line,'\t',1,draws);
            if (columns.size()<3 || !columns.subList(0,2).equals(FULL.subList(0,2)))
                throw new IOException("Expected covariate, cell_type and consecutively indexed draw columns.");
            int nDraws = columns.size()-2;
            for (int j=0;j<nDraws;j++) if (!columns.get(j+2).equals("draw_"+j)) throw new IOException("Missing or shuffled draw column " + j);
            for (int i=0;i<rows.size();i++) {
                line = file.readLine();
                if (line == null) throw new IOException("The beta draw table is missing a covariate/cell-type row.");
                List<String> fields = parse(line,'\t',i+2,draws);
                Stats z=rows.get(i);
                if (fields.size()!=columns.size() || !fields.get(0).equals(z.covariate) || !fields.get(1).equals(z.type))
                    throw new IOException("Beta draw row order, identifiers or width disagree at row " + (i+2));
                double[] selected = new double[nDraws];
                int count = 0;
                for (int j=2;j<fields.size();j++) {
                    double beta = number(fields.get(j));
                    if (!Double.isFinite(beta)) nonfinite++;
                    if (Math.abs(beta) > 0.001) selected[count++] = beta;
                }
                double prob = (double) count/nDraws;
                double mean = count==0 ? 0 : CellexStatistics.numpySum(Arrays.copyOf(selected,count),false)/count;
                if (full && (z.inclusion != prob || !sameMean(z.nonzero,mean)))
                    throw new IOException("Stored probabilities or conditional means disagree with beta draws at row " + (i+2));
                rows.set(i,new Stats(z.covariate,z.type,z.intercept,prob,mean,z.sampleTotal));
            }
            if (file.readLine()!=null) throw new IOException("The beta draw table has an extra effect row.");
            return new Loaded(rows,nDraws,nonfinite);
        }
    }

    private static boolean sameMean(double stored, double mean) {
        if (Double.compare(stored,mean)==0 || stored==mean) return true;
        return Double.isFinite(stored) && Double.isFinite(mean) && Math.abs(stored-mean) <= 1e-14 + 1e-13*Math.abs(mean);
    }

    private static double number(String value) {
        return switch (value) {
            case "nan", "NaN", "NA" -> Double.NaN;
            case "inf", "+inf", "Infinity", "+Infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-Infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        };
    }
}
