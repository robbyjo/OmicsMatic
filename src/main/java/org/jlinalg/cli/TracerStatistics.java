/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

/** Numerical definitions used by dr.stats.DiscreteStatistics and dr.inference.trace.TraceCorrelation. */
final class TracerStatistics {
    private TracerStatistics() {}
    static final String HEADER = "chain\tparameter\ttype\tn\tstatus\tmean\tstderr_mean\tsd\tvariance\tmedian\tmin\tmax\tgeometric_mean\tq025\tq975\tq25\tq75\thpd_low\thpd_high\thpd50_low\thpd50_high\tact\tess\tmode\tmode_count\tmode_probability";
    static final String FREQ_HEADER = "chain\tparameter\tvalue\tcount\tprobability\tcredible95";
    record Outcome(String summary, List<String> frequencies, String warning) {}

    static Outcome analyse(String chain, String parameter, TracerChain.Type type, double[] values,
                           List<String> labels, long step) {
        Map<String,String> fields = new HashMap<>();
        fields.put("chain", chain);
        fields.put("parameter", parameter);
        fields.put("type", type.name());
        fields.put("n", Integer.toString(values.length));
        fields.put("status", "ok");
        String warning = "";
        List<String> frequencies = new ArrayList<>();
        if (type != TracerChain.Type.CATEGORICAL && Arrays.stream(values).anyMatch(x -> !Double.isFinite(x))) {
            fields.put("status", "nonfinite-input");
            warning = "Retained nonfinite values prevent numerical diagnostics.";
        } else {
            if (type != TracerChain.Type.CATEGORICAL) {
                numeric(fields, values, step);
                if (fields.get("status").equals("constant"))
                    warning = "Constant trace. The original has no reportable ACT or ESS.";
                if (fields.get("status").equals("numerical-overflow"))
                    warning = "Arithmetic exceeded the finite precision of the trace analysis.";
            }
            if (type != TracerChain.Type.REAL) {
                if (type == TracerChain.Type.INTEGER && Arrays.stream(values).anyMatch(x -> (int)x != x))
                    warning += (warning.isEmpty() ? "" : " ") + "Tracer inferred integer type from the printed tokens. Its discrete counts convert to 32-bit integers; numerical summaries retain original values.";
                Map<Integer,Integer> counts = new TreeMap<>();
                for (double x : values) counts.merge((int)x, 1, Integer::sum);
                List<Integer> rank = new ArrayList<>(counts.keySet());
                // Stable sort preserves the upstream numeric code order at equal frequency.
                rank.sort(Comparator.comparingInt(counts::get).reversed());
                int mode = rank.get(0);
                fields.put("mode", label(type, labels, mode));
                fields.put("mode_count", Integer.toString(counts.get(mode)));
                put(fields, "mode_probability", (double) counts.get(mode)/values.length);
                double cumulative = 0;
                for (int code : rank) {
                    double probability = (double) counts.get(code)/values.length;
                    String credible = type == TracerChain.Type.CATEGORICAL ? Boolean.toString(cumulative < .95) : "NA";
                    frequencies.add(String.join("\t", chain, parameter, label(type, labels, code),
                            Integer.toString(counts.get(code)), Double.toString(probability), credible));
                    cumulative += probability;
                }
            }
            if (values.length < 5)
                warning += (warning.isEmpty() ? "" : " ") + "Fewer than five retained samples; Tracer suppresses most estimates in its graphical summary.";
        }
        return new Outcome(String.join("\t", Arrays.stream(HEADER.split("\t"))
                .map(key -> fields.getOrDefault(key, "NA")).toList()), frequencies, warning);
    }

    private static String label(TracerChain.Type type, List<String> labels, int code) {
        return type == TracerChain.Type.CATEGORICAL ? labels.get(code) : Integer.toString(code);
    }

    private static void put(Map<String,String> out, String name, double value) {
        if (Double.isFinite(value)) out.put(name, Double.toString(value));
        else out.put("status", "numerical-overflow");
    }

    private static void numeric(Map<String,String> out, double[] values, long step) {
        double[] sorted = values.clone();
        Arrays.sort(sorted);
        double min = sorted[0], max = sorted[sorted.length-1];
        put(out, "min", min);
        put(out, "max", max);
        if (min == max) {
            out.put("status", "constant");
            put(out, "mean", values[0]);
            put(out, "sd", 0);
            put(out, "variance", 0);
            put(out, "stderr_mean", 0);
            // The 1.7.2 constant shortcut leaves the order-statistic fields uninitialized.
            return;
        }
        double sum = 0;
        for (double value : values) sum += value;
        double mean = sum / values.length;
        double squared = 0;
        double logSum = 0;
        for (double value : values) {
            double delta = value - mean;
            squared += delta*delta;
            if (min > 0) logSum += Math.log(value);
        }
        double variance = squared/(values.length-1);
        put(out, "mean", mean);
        put(out, "variance", variance);
        put(out, "sd", Math.sqrt(variance));
        if (min > 0) put(out, "geometric_mean", Math.exp(logSum/values.length));
        put(out, "median", quantile(sorted, .5));
        put(out, "q025", quantile(sorted, .025));
        put(out, "q975", quantile(sorted, .975));
        put(out, "q25", quantile(sorted, .25));
        put(out, "q75", quantile(sorted, .75));
        hpd(out, sorted, .95, "hpd");
        hpd(out, sorted, .5, "hpd50");
        if (step > 0) correlation(out, values, mean, step);
    }

    private static double quantile(double[] sorted, double q) {
        return sorted[(int)Math.ceil(q*sorted.length)-1];
    }

    private static void hpd(Map<String,String> fields, double[] sorted, double mass, String prefix) {
        int n = (int)Math.round(mass * sorted.length);
        int first = 0;
        double minimumWidth = Double.MAX_VALUE;
        for (int i = 0; i <= sorted.length-n; i++) {
            double width = Math.abs(sorted[i+n-1]-sorted[i]);
            if (width < minimumWidth) {
                minimumWidth = width;
                first = i;
            }
        }
        put(fields, prefix+"_low", sorted[first]);
        put(fields, prefix+"_high", sorted[first+n-1]);
    }

    private static void correlation(Map<String,String> out, double[] values, double mean, long step) {
        int maxLag = Math.min(values.length-1, 2000);
        double zero = 0, previous = 0, spectral = 0;
        for (int lag = 0; lag < maxLag; lag++) {
            double gamma = 0;
            for (int i = 0; i < values.length-lag; i++)
                gamma += (values[i]-mean)*(values[i+lag]-mean);
            gamma /= values.length-lag;
            if (lag == 0) {
                zero = gamma;
                spectral = gamma;
            } else if (lag % 2 == 0) {
                if (previous+gamma <= 0) break;
                spectral += 2*(previous+gamma);
            }
            previous = gamma;
        }
        double act = zero == 0 ? 0 : step*spectral/zero;
        put(out, "act", act);
        put(out, "ess", act == 0 ? 1 : (double)step*values.length/act);
        put(out, "stderr_mean", Math.sqrt(spectral/values.length));
    }
}
