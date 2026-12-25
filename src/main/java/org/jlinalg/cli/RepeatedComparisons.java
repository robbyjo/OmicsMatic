/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.stats.MixedComparisons;
import org.jlinalg.stats.MixedComparisons.Difference;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Follow-ups on complete blocks, after the subject and factor assignments have been checked. */
final class RepeatedComparisons {
    private RepeatedComparisons() {}

    private record Pair(String family, String first, String second, int n1, int n2, Difference d) {}

    private static final class Sample {
        int n;
        double mean, ss;
        void add(double x) {
            double delta = x - mean;
            mean += delta / ++n;
            ss += delta * (x - mean);
        }
        double variance() { return ss / (n - 1); }
    }

    static void write(Path dir, List<RepeatedFactorial.Row> data, RepeatedFactorial.Result fit,
                      Map<String,String> opts, Map<String,Object> meta, List<String> warnings,
                      boolean gg, boolean oneWay, double alpha) throws IOException {
        String compare = opts.getOrDefault("compare","none");
        if (compare.equals("none")) {
            for (String key : List.of("control","adjust","alpha","family"))
                if (opts.containsKey(key)) throw new IOException("Choose --compare before using --" + key);
            return;
        }
        if (oneWay ? !compare.equals("B") : !Set.of("A-within-B","B-within-A").contains(compare))
            throw new IOException(oneWay ? "Choose --compare B for one-way"
                    : "Choose --compare A-within-B or B-within-A for matched subjects");
        String adjustment = opts.getOrDefault("adjust","holm");
        if (!Set.of("holm","holm-sidak","none","sidak","bonferroni","dunnett").contains(adjustment))
            throw new IOException("Choose --adjust holm, holm-sidak, sidak, bonferroni, dunnett or none");
        boolean joint = switch (opts.getOrDefault("family","separate")) {
            case "separate" -> false;
            case "joint" -> true;
            default -> throw new IOException("Choose --family joint or separate");
        };
        boolean paired = !compare.equals("A-within-B");
        String control = opts.get("control");
        if (adjustment.equals("dunnett")) {
            if (control == null || !paired || (joint && !oneWay))
                throw new IOException("Dunnett requires --control and separate comparisons across B within each group");
            warnings.add("Dunnett uses the equal-replication shared-control t reference with correlation 0.5."
                    + (gg ? " With paired standard errors, treat this calibration as an approximation. Check the covariance assumptions." : ""));
            meta.put("dunnett_reference_correlation",0.5);
        }
        // A column of observations is indexed by subject, never by physical row order.
        var strata = new TreeMap<String,Map<String,Map<String,Double>>>();
        for (var row : data) {
            String stratum = paired ? row.a() : row.b();
            String level = paired ? row.b() : row.a();
            strata.computeIfAbsent(stratum, k -> new TreeMap<>())
                    .computeIfAbsent(level, k -> new TreeMap<>()).put(row.subject(), row.value());
        }

        // Pooled B comparisons use the B error. At a fixed B, differences between
        // independent groups use the full within-cell SS, including subject variation.
        double ss = 0;
        int df = 0;
        if (!gg) {
            for (var e : fit.effects()) {
                if (e.term().equals("B") || (!paired && e.term().equals("A"))) {
                    ss += e.errorSS();
                    df += e.errorDf();
                }
            }
        }
        String method = gg ? (paired ? "paired" : "welch") : (paired ? "pooled-residual" : "pooled-within-cell");
        var family = new ArrayList<Pair>();
        long comparisons = 0;
        try (var table = output(dir,"pairs.tsv","family","first","second","n_first","n_second",
                "estimate","se","df","t","p","adjusted","lower","upper","method","family_size")) {
            for (var entry : strata.entrySet()) {
                var values = entry.getValue();
                if (control != null && !values.containsKey(control))
                    throw new IOException("Unknown --control. Use a label of the compared factor in every stratum");
                var levels = new ArrayList<>(values.keySet());
                int n = levels.size();
                long size = control == null ? (long)n * (n - 1) / 2 : n - 1L;
                if (size + family.size() > 1_000_000)
                    throw new IOException("Over one million comparisons in a family. Check categories or specify a control");
                comparisons += size;
                for (int i = 0; i < n; i++) {
                    String first = levels.get(i);
                    if (first.equals(control)) continue;
                    List<String> others = control == null ? levels.subList(i+1,n) : List.of(control);
                    for (String second : others) {
                        var x = values.get(first);
                        var y = values.get(second);
                        try {
                            Difference d = difference(x, y, paired, gg, ss, df);
                            family.add(new Pair(entry.getKey(),first,second,x.size(),y.size(),d));
                        } catch (IllegalArgumentException ex) {
                            throw new IOException("Cannot compare " + first + " and " + second + " in "
                                    + entry.getKey() + ". Check replication and variability. " + ex.getMessage(),ex);
                        }
                    }
                }
                if (!joint) {
                    emit(table,family,adjustment,method,alpha);
                    family.clear();
                }
            }
            if (joint) emit(table,family,adjustment,method,alpha);
        }
        meta.put("compare",compare);
        meta.put("pair_method",method);
        meta.put("adjust",adjustment);
        meta.put("alpha",alpha);
        meta.put("family",joint ? "joint" : "separate");
        meta.put("comparisons",comparisons);
        if (control != null) meta.put("control",control);
        warnings.add(gg ? "Greenhouse-Geisser applies to the omnibus tests only. Pairwise tests use "
                + (paired ? "subject-matched differences." : "visit-specific Welch variances.")
                : "Pairwise tests assume sphericity and use " + method + " variance.");
        if (strata.size() > 1)
            warnings.add(joint ? "All listed contrasts form one adjustment family."
                    : "Adjustments are separate by stratum. Use --family joint if all strata form one family.");
        if (adjustment.contains("sidak"))
            warnings.add("Sidak assumes independent tests. Review dependence among contrasts sharing observations.");
        if (adjustment.startsWith("holm"))
            warnings.add("Holm procedures adjust p-values. Confidence intervals are pointwise.");
        if (adjustment.equals("none"))
            warnings.add("No multiplicity correction. Confidence intervals are pointwise.");
    }

    private static Difference difference(Map<String,Double> x, Map<String,Double> y,
                                         boolean paired, boolean gg, double ss, int df) {
        Sample a = new Sample();
        if (paired) {
            for (var obs : x.entrySet()) a.add(obs.getValue() - y.get(obs.getKey()));
            if (gg) return new Difference(a.mean,Math.sqrt(a.variance()/a.n),a.n-1);
            return new Difference(a.mean,Math.sqrt((ss/df)*(2.0/a.n)),df);
        }
        Sample b = new Sample();
        double origin = x.values().iterator().next();
        for (double v : x.values()) a.add(v - origin);
        for (double v : y.values()) b.add(v - origin);
        if (gg) return MixedComparisons.welch(a.n,a.mean,a.variance(),b.n,b.mean,b.variance());
        return new Difference(a.mean-b.mean,Math.sqrt((ss/df)*(1.0/a.n + 1.0/b.n)),df);
    }

    private static void emit(VariantScoreAnalysis.TableWriter out, List<Pair> family,
                             String adjustment, String method, double alpha) throws IOException {
        var tests = family.stream().map(Pair::d).toList();
        var results = adjustment.equals("dunnett") ? RepeatedDunnett.adjust(tests,alpha)
                : MixedComparisons.adjust(tests,0,adjustment,alpha);
        for (int i = 0; i < family.size(); i++) {
            var p = family.get(i);
            var r = results.get(i);
            Difference d = p.d;
            out.printRecord(p.family,p.first,p.second,p.n1,p.n2,d.estimate(),d.se(),d.df(),d.t(),
                    d.p(),r.adjusted(),r.lower(),r.upper(),method,family.size());
        }
    }
}
