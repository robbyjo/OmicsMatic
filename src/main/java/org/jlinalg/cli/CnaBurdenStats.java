/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.function.ToDoubleFunction;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import org.jlinalg.stats.FisherTables;
import org.jlinalg.stats.Monocle131Statistics;

/** Exploratory comparisons of patients with any event and of per-patient event counts. */
final class CnaBurdenStats {
    private CnaBurdenStats() {}

    private record Test(long n, double prevalence, double statistic, double burden) {}
    private record Pair(String first, String second, Test test) {}

    static void write(Path dir, Map<String,List<Integer>> counts, List<String> warnings) throws IOException {
        var names = counts.keySet().stream().sorted().toList();
        for (var group : counts.values()) {
            if (group.isEmpty() || group.stream().anyMatch(n -> n == null || n < 0))
                throw new IOException("Supply nonempty groups with nonnegative event counts.");
        }
        warnings.add("Exploratory group comparisons use patients as the units. Review small groups and ties "
                + "before interpreting asymptotic rank tests. Holm adjustment uses the defined pairs for each endpoint separately.");
        var global = compare(names.stream().map(counts::get).toList(), true, "All groups", warnings);
        var pairs = new ArrayList<Pair>();
        for (int i=0; i<names.size(); i++) for (int j=i+1; j<names.size(); j++) {
            String a = names.get(i), b = names.get(j);
            var test = compare(List.of(counts.get(a), counts.get(b)), false, a+" vs "+b, warnings);
            pairs.add(new Pair(a, b, test));
        }
        double[] prevalence = holm(pairs, Test::prevalence);
        double[] burden = holm(pairs, Test::burden);
        try (var out = VariantScoreAnalysis.output(dir, "comparisons.tsv", "scope", "group1", "group2", "n",
                "prevalence_p", "burden_statistic", "burden_p", "prevalence_holm", "burden_holm")) {
            out.printRecord("global", "NA", "NA", global.n(), field(global.prevalence()),
                    field(global.statistic()), field(global.burden()), "NA", "NA");
            for (int i=0; i<pairs.size(); i++) {
                var pair = pairs.get(i);
                var test = pair.test();
                out.printRecord("pair", pair.first(), pair.second(), test.n(), field(test.prevalence()),
                        field(test.statistic()), field(test.burden()), field(prevalence[i]), field(burden[i]));
            }
        }
    }

    private static String field(double x) {
        return Double.isFinite(x) ? Double.toString(x) : "NA";
    }

    private static double[] holm(List<Pair> pairs, ToDoubleFunction<Test> endpoint) {
        double[] p = pairs.stream().map(Pair::test).mapToDouble(endpoint).toArray();
        double[] adjusted = Monocle131Statistics.holm(Arrays.stream(p).filter(Double::isFinite).toArray());
        for (int i=0,j=0; i<p.length; i++) if (Double.isFinite(p[i])) p[i] = adjusted[j++];
        return p;
    }

    private static Test compare(List<List<Integer>> groups, boolean global, String label, List<String> warnings) {
        long n = groups.stream().mapToLong(List::size).sum();
        if (groups.size()<2) {
            warnings.add(label+" comparisons unavailable. Supply at least two groups.");
            return new Test(n, Double.NaN, Double.NaN, Double.NaN);
        }
        var ranks = new TreeMap<Integer,Double>();
        int[][] table = new int[groups.size()][2];
        long positive = 0;
        for (int i=0; i<groups.size(); i++) {
            for (int count : groups.get(i)) {
                ranks.merge(count, 1.0, Double::sum);
                table[i][count>0 ? 0 : 1]++;
            }
            positive += table[i][0];
        }
        double prevalence = Double.NaN;
        if (positive==0 || positive==n) {
            warnings.add(label+" prevalence unavailable. All patients have the same event status.");
        } else {
            try {
                prevalence = probability(FisherTables.test(table, FisherTables.DEFAULT_WORK).probability(),
                        label+" prevalence", warnings);
            } catch (FisherTables.Limit ex) {
                warnings.add(label+" prevalence unavailable. The exact Fisher test exceeded capacity. "
                        + "Review group sizes and table dimensions.");
            }
        }
        if (ranks.size()==1) {
            warnings.add(label+" burden unavailable. All event counts are identical.");
            return new Test(n, prevalence, Double.NaN, Double.NaN);
        }

        // Replace frequencies by pooled midranks centered at (n+1)/2. Their sum
        // of squares incorporates the tie correction in both rank statistics.
        double before = 0, ss = 0;
        for (var e : ranks.entrySet()) {
            double size = e.getValue();
            double rank = before + (size-n)/2;
            ss += size*rank*rank;
            before += size;
            e.setValue(rank);
        }
        double statistic, p;
        if (global) {
            double between = 0;
            for (var group : groups) {
                double sum = group.stream().mapToDouble(ranks::get).sum();
                between += sum*sum/group.size();
            }
            statistic = (n-1)*between/ss;
            p = ChiSquare.cumulative(statistic, groups.size()-1, false, false);
        } else {
            // R reports W as the U statistic for the first sample.
            double product = (double)groups.get(0).size()*groups.get(1).size();
            double centered = groups.get(0).stream().mapToDouble(ranks::get).sum();
            statistic = centered + product/2;
            double variance = product*ss/(n*(n-1.0));
            double z = (centered - 0.5*Math.signum(centered))/Math.sqrt(variance);
            p = 2*Normal.cumulative(-Math.abs(z), 0, 1, true, false);
        }
        return new Test(n, prevalence, statistic, probability(p, label+" burden", warnings));
    }

    private static double probability(double p, String endpoint, List<String> warnings) {
        if (p>0 && p<=1) return p;
        warnings.add(endpoint+" P value unavailable. The tail probability is outside the representable range.");
        return Double.NaN;
    }
}
