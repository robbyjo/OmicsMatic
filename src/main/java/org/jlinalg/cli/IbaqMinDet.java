/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.ProteinGroupsCli.Protein;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.PerseusCli.ibaqPass;
import static org.jlinalg.cli.PerseusStatistics.ibaqTwo;

/** Deterministic per-sample MinDet on retained log2 observations, with optional paired sensitivity checks. */
final class IbaqMinDet {
    private IbaqMinDet() {}
    private static final double DEFAULT = 0.01;

    record Settings(double primary, double[] probabilities, boolean grid) {}
    record Fills(Settings settings, double[][] thresholds, long imputed) {}

    private static double probability(String raw) throws IOException {
        try {
            BigDecimal x = new BigDecimal(raw.strip());
            double q = x.doubleValue();
            if (x.signum() >= 0 && x.compareTo(BigDecimal.ONE) <= 0 && (q != 0 || x.signum() == 0))
                return q;
        } catch (NumberFormatException ignored) {
            // Give the same actionable diagnostic for syntax and range errors.
        }
        throw new IOException("Use a probability from 0 to 1 for --mindet-q and each --mindet-grid entry");
    }

    static Settings settings(Map<String,String> opts) throws IOException {
        double primary = probability(opts.getOrDefault("mindet-q", "0.01"));
        boolean grid = opts.containsKey("mindet-grid");
        var values = new TreeSet<Double>();
        if (grid) {
            for (String s : opts.get("mindet-grid").split(",", -1))
                if (!values.add(probability(s))) throw new IOException("Remove repeated --mindet-grid probabilities");
        }
        values.add(primary);
        return new Settings(primary, values.stream().mapToDouble(Double::doubleValue).toArray(), grid);
    }

    /** R quantile(type=7) on the sorted prefix. Preserve tied values exactly. */
    static double quantile(double[] sorted, int n, double q) {
        if (n == 0) return Double.NaN;
        double index = 1 + (n - 1) * q;
        int lo = (int)index - 1;
        double h = index - Math.floor(index);
        if (h == 0 || sorted[lo] == sorted[lo + 1]) return sorted[lo];
        return (1 - h) * sorted[lo] + h * sorted[lo + 1];
    }

    static Fills fill(Path dir, Settings settings, List<String> samples, List<Protein> rows, boolean testing,
                      Map<String,Object> manifest, List<String> warnings) throws IOException {
        double[] qs = settings.probabilities();
        int primary = Arrays.binarySearch(qs, settings.primary());
        double[][] thresholds = new double[qs.length][samples.size()];
        int[] observed = new int[samples.size()];
        double[] column = new double[rows.size()];
        long imputed = 0;
        boolean standard = settings.primary() == DEFAULT;
        String[] names = standard ? new String[]{"sample","observed","q01"}
                : new String[]{"sample","observed","q","log2_value"};
        manifest.put("mindet_quantile", settings.primary());
        try (var replacements = output(dir, "imputed.tsv", "protein_id","sample","log2_value");
             var main = output(dir, "quantiles.tsv", names)) {
            for (int j = 0; j < samples.size(); j++) {
                int count = 0;
                for (Protein row : rows) {
                    double v = row.values()[j];
                    if (!Double.isNaN(v)) column[count++] = v;
                }
                observed[j] = count;
                String sample = samples.get(j);
                if (count == 0 && !rows.isEmpty()) {
                    if (testing)
                        throw new IOException("Cannot compute MinDet for " + sample + ". Check the design and eligible intensities");
                    warnings.add("No observed values for " + sample +
                            ". MinDet left NA. Check sample assignment before downstream analysis.");
                }
                // All settings use the same donors. Only the primary fill enters the regular output matrix.
                Arrays.sort(column, 0, count);
                for (int k = 0; k < qs.length; k++) thresholds[k][j] = quantile(column, count, qs[k]);
                double fill = thresholds[primary][j];
                Object value = count == 0 ? "NA" : fill;
                if (standard) main.printRecord(sample, count, value);
                else main.printRecord(sample, count, settings.primary(), value);
                if (count == 0) continue;
                for (Protein row : rows) {
                    if (!Double.isNaN(row.values()[j])) continue;
                    row.values()[j] = fill;
                    replacements.printRecord(row.id(), sample, fill);
                    imputed++;
                }
            }
        }
        if (settings.grid()) {
            manifest.put("mindet_grid", Arrays.stream(qs).boxed().toList());
            try (var table = output(dir, "mindet-quantiles.tsv", "q","primary","sample","observed","missing","log2_value")) {
                for (int k = 0; k < qs.length; k++) {
                    for (int j = 0; j < samples.size(); j++)
                        table.printRecord(qs[k], k == primary, samples.get(j), observed[j], rows.size() - observed[j],
                                observed[j] == 0 ? "NA" : thresholds[k][j]);
                }
            }
        }
        if (!standard || settings.grid())
            warnings.add("MinDet uses observed log2 values after filtering. Primary q=" + settings.primary()
                    + ". Check replacement values and report the settings used. The P230 paper does not give a quantile.");
        return new Fills(settings, thresholds, imputed);
    }

    private static final class Totals {
        long pass, gained, lost;
    }

    private static final class Model {
        final boolean primaryPass;
        int passes;
        double minP = 1, maxP = 0;

        Model(boolean primaryPass) { this.primaryPass = primaryPass; }

        boolean record(double p, boolean pass, Totals totals) {
            minP = Math.min(minP, p);
            maxP = Math.max(maxP, p);
            if (pass) {
                passes++;
                totals.pass++;
                if (!primaryPass) totals.gained++;
            } else if (primaryPass) totals.lost++;
            return primaryPass != pass;
        }

        String status(int n) { return passes == 0 ? "NEVER" : passes == n ? "ALWAYS" : "CHANGES"; }
    }

    private static final class Range {
        final int missing, missingRef;
        final Model pooled, welch;
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;

        Range(double[] baseline, BitSet mask, int[] a, int[] b) {
            missing = missing(mask, a);
            missingRef = missing(mask, b);
            pooled = new Model(ibaqPass(ibaqTwo(baseline, a, b, false)));
            welch = new Model(ibaqPass(ibaqTwo(baseline, a, b, true)));
        }

        private static int missing(BitSet mask, int[] arm) {
            int count = 0;
            for (int j : arm) if (!mask.get(j)) count++;
            return count;
        }
    }

    static void compare(Path dir, String reference, Map<String,List<Integer>> groups, List<Protein> rows,
                        List<BitSet> observed, Fills fills, Map<String,Object> manifest,
                        List<String> warnings) throws IOException {
        var indices = IbaqSensitivity.indices(groups, reference);
        int[] ref = indices.remove(reference);
        var ranges = new LinkedHashMap<String,Range[]>();
        for (var arm : indices.entrySet()) {
            Range[] perProtein = new Range[rows.size()];
            for (int i = 0; i < rows.size(); i++)
                perProtein[i] = new Range(rows.get(i).values(), observed.get(i), arm.getValue(), ref);
            ranges.put(arm.getKey(), perProtein);
        }

        double[] qs = fills.settings().probabilities();
        double[] trial = new double[fills.thresholds()[0].length];
        long pooledChanges = 0, welchChanges = 0, zero = 0;
        try (var tests = output(dir, "mindet-contrasts.tsv", "q","primary","protein_id","group","reference",
                     "imputed_group","imputed_reference","difference","pooled_se","pooled_df","pooled_t","pooled_p",
                     "pooled_pass","welch_se","welch_df","welch_t","welch_p","welch_pass","pooled_changed","welch_changed");
             var summary = output(dir, "mindet-summary.tsv", "q","group","reference","contrasts","affected",
                     "pooled_pass","pooled_gained","pooled_lost","welch_pass","welch_gained","welch_lost");
             var stability = output(dir, "mindet-stability.tsv", "protein_id","group","reference","imputed_group",
                     "imputed_reference","settings","min_difference","max_difference","pooled_passes","pooled_min_p",
                     "pooled_max_p","pooled_status","welch_passes","welch_min_p","welch_max_p","welch_status")) {
            for (int k = 0; k < qs.length; k++) {
                boolean primary = qs[k] == fills.settings().primary();
                for (var arm : indices.entrySet()) {
                    String name = arm.getKey();
                    int[] sample = arm.getValue();
                    Range[] tracked = ranges.get(name);
                    Totals pool = new Totals(), welch = new Totals();
                    int affected = 0;
                    for (int i = 0; i < rows.size(); i++) {
                        Protein protein = rows.get(i);
                        Range r = tracked[i];
                        double[] values = protein.values();
                        if (r.missing + r.missingRef > 0) {
                            affected++;
                            if (!primary) {
                                BitSet mask = observed.get(i);
                                System.arraycopy(values, 0, trial, 0, trial.length);
                                for (int j = mask.nextClearBit(0); j < trial.length; j = mask.nextClearBit(j + 1))
                                    trial[j] = fills.thresholds()[k][j];
                                values = trial;
                            }
                        }
                        var a = ibaqTwo(values, sample, ref, false);
                        var b = ibaqTwo(values, sample, ref, true);
                        if (a.se() == 0 || b.se() == 0) zero++;
                        boolean p = ibaqPass(a), w = ibaqPass(b);
                        boolean changedP = r.pooled.record(a.p(), p, pool);
                        boolean changedW = r.welch.record(b.p(), w, welch);
                        r.min = Math.min(r.min, a.difference());
                        r.max = Math.max(r.max, a.difference());
                        tests.printRecord(qs[k],primary,protein.id(),name,reference,r.missing,r.missingRef,a.difference(),
                                a.se(),a.df(),a.statistic(),a.p(),p,b.se(),b.df(),b.statistic(),b.p(),w,changedP,changedW);
                        if (k == qs.length - 1) {
                            String ps = r.pooled.status(qs.length), ws = r.welch.status(qs.length);
                            if (ps.equals("CHANGES")) pooledChanges++;
                            if (ws.equals("CHANGES")) welchChanges++;
                            stability.printRecord(protein.id(),name,reference,r.missing,r.missingRef,qs.length,r.min,r.max,
                                    r.pooled.passes,r.pooled.minP,r.pooled.maxP,ps,
                                    r.welch.passes,r.welch.minP,r.welch.maxP,ws);
                        }
                    }
                    summary.printRecord(qs[k],name,reference,rows.size(),affected,pool.pass,pool.gained,pool.lost,
                            welch.pass,welch.gained,welch.lost);
                }
            }
        }
        manifest.put("mindet_pooled_changes", pooledChanges);
        manifest.put("mindet_welch_changes", welchChanges);
        manifest.put("mindet_zero_se_rows", zero);
        if (zero > 0) warnings.add("Grid rows with zero standard error (" + zero + ") use t=0 and P=1.");
        warnings.add("MinDet comparison over " + qs.length + " settings. Decisions vary for " + pooledChanges
                + " pooled and " + welchChanges + " Welch comparisons. Review mindet-stability.tsv."
                + " Use these settings for sensitivity analysis only. Do not choose a quantile by its P values.");
    }
}
