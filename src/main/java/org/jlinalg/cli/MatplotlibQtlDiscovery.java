/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class MatplotlibQtlDiscovery {
    static final Set<String> OPTIONS = Set.of("input","out","gene","p","tested-count","release-p-cutoff",
            "max-logp","steps-per-unit","title");
    static final String HELP = """
            matplotlib qtl-discovery --input ASSOCIATIONS.tsv[.gz] --out NEW [--gene gene_id --p pval_nominal]
              [--tested-count N] [--release-p-cutoff P] [--max-logp 20 --steps-per-unit 10] [--title TEXT]
              Counts tested features whose minimum P is strictly below each threshold. Input may have
              one or many associations per feature. Supply the total tested if some features are absent.
              For a filtered release, --release-p-cutoff declares completeness below that P value.
              Writes discovery.tsv and discovery.svg. Ambiguous counts have lower and upper bounds.
            """;

    record Point(int index, double exponent, double threshold, long lower, long upper, long tested) {
        double lowFraction() { return (double) lower/tested; }
        double highFraction() { return (double) upper/tested; }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path input = Path.of(FollowupSupport.required(options,"input"));
        String geneCol = options.getOrDefault("gene","gene_id"), pCol = options.getOrDefault("p","pval_nominal");
        if (geneCol.equals(pCol)) throw new IOException("Select distinct feature and P-value columns");
        int max = Integer.parseInt(options.getOrDefault("max-logp","20"));
        int steps = Integer.parseInt(options.getOrDefault("steps-per-unit","10"));
        if (max < 1 || max > 308 || steps < 1 || (long) max*steps > 100000)
            throw new IOException("Choose a maximum exponent in 1..308 and a positive resolution giving at most 100,001 thresholds");
        boolean filtered = options.containsKey("release-p-cutoff");
        double cutoff = FollowupSupport.number(options,"release-p-cutoff",1);
        if (!(cutoff > 0 && cutoff <= 1)) throw new IOException("--release-p-cutoff must be in (0,1]");
        Map<String,Double> minima = new HashMap<>();
        long rowCount = 0, missing = 0, zero = 0;
        try (var table = IntogenTables.open(input,List.of(geneCol,pCol))) {
            for (var row : table) {
                rowCount++;
                if (!row.isConsistent()) throw new IOException("Wrong number of fields in input record " + rowCount);
                String gene = row.get(geneCol);
                if (gene.isBlank()) throw new IOException("Missing feature ID in record " + rowCount);
                double p = IntogenTables.numeric(row.get(pCol));
                if (Double.isNaN(p)) {
                    missing++;
                    minima.putIfAbsent(gene,Double.POSITIVE_INFINITY);
                } else {
                    if (!(p >= 0 && p <= 1)) throw new IOException("P outside [0,1] in record " + rowCount);
                    if (p == 0) zero++;
                    minima.merge(gene, p, Math::min);
                }
            }
        }
        if (minima.isEmpty()) throw new IOException("No feature rows were supplied");
        long tested = Long.parseLong(options.getOrDefault("tested-count",Integer.toString(minima.size())));
        if (tested < minima.size()) throw new IOException("--tested-count is smaller than the number of distinct input features");
        double[] sorted = minima.values().stream().mapToDouble(Double::doubleValue).filter(Double::isFinite).sorted().toArray();
        long allMissing = minima.size()-sorted.length;
        long absent = tested-minima.size();
        if (missing > 0) warnings.add(missing + " missing P values in the input; " + allMissing + " features have no finite P. Check the plotted bounds.");
        if (zero > 0) warnings.add(zero + " input P values were zero. They are included at every positive threshold; verify the reporting precision.");
        if (absent > 0) warnings.add(absent + " of the specified tested features have no input row. See the denominator and bounds in discovery.tsv.");
        int unresolved = 0;
        var points = new Point[max*steps+1];
        try (var tab = VariantScoreAnalysis.output(dir,"discovery.tsv","index","neg_log10_threshold","p_threshold",
                "count","tested","fraction","count_lower","count_upper","fraction_lower","fraction_upper")) {
            for (int i = 0; i < points.length; i++) {
                double exponent = (double) i/steps;
                double threshold = Math.pow(10,-exponent);
                long lower = countBelow(sorted, threshold);
                long upper;
                if (!filtered) upper = lower+absent+allMissing;
                else if (threshold <= cutoff) upper = lower+allMissing;
                else upper = tested;
                var point = new Point(i,exponent,threshold,lower,upper,tested);
                points[i] = point;
                boolean exact = lower == upper;
                if (!exact) unresolved++;
                tab.printRecord(i,exponent,threshold,exact ? Long.toString(lower) : "NA",tested,
                        exact ? Double.toString(point.lowFraction()) : "NA",lower,upper,point.lowFraction(),point.highFraction());
            }
        }
        if (unresolved > 0) warnings.add(unresolved + " thresholds have incomplete counts. Supply complete feature minima or confirm the reporting cutoff and tested denominator.");
        MatplotlibDiscoverySvg.write(dir.resolve("discovery.svg"),options.getOrDefault("title","QTL discoveries by significance threshold"),points);
        manifest.put("input_sha256",FollowupSupport.hash(input));
        manifest.put("association_rows",rowCount);
        manifest.put("observed_features",minima.size());
        manifest.put("tested_features",tested);
        manifest.put("denominator_source",options.containsKey("tested-count") ? "supplied tested count" : "distinct input features");
        manifest.put("missing_p_values",missing);
        manifest.put("features_without_finite_p",allMissing);
        manifest.put("unresolved_thresholds",unresolved);
        manifest.put("comparison","minimum P < threshold");
        if (filtered) manifest.put("release_p_cutoff",cutoff);
    }

    private static int countBelow(double[] sorted, double p) {
        int low = 0, high = sorted.length;
        while (low < high) {
            int mid = low+(high-low)/2;
            if (sorted[mid] < p) low=mid+1;
            else high=mid;
        }
        return low;
    }
    private MatplotlibQtlDiscovery() {}
}
