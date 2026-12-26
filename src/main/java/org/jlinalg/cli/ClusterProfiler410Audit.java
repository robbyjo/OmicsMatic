/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.cli.ClusterProfiler410Input.Gene;
import org.jlinalg.cli.ClusterProfiler410Input.Input;

/** Independent checks for the filtered clusterProfiler 4.10.1 GSEA table (DOSE 3.28.2, fgsea 1.28.0). */
final class ClusterProfiler410Audit {
    private ClusterProfiler410Audit() {}

    private static final String HEADER = "ID\tDescription\tsetSize\tenrichmentScore\tNES\tpvalue\tp.adjust"
            + "\tqvalue\trank\tleading_edge\tcore_enrichment\tcondition";
    private static final Pattern NUMBER = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private record Order(double adjusted, double magnitude, String id) {}

    static int check(Input input, Path table) throws IOException {
        var conditions = List.copyOf(input.rankings().keySet());
        int count = 0, condition = -1;
        Set<String> reported = new HashSet<>();
        Map<String,List<Integer>> positions = new HashMap<>();
        Order previous = null;
        try (var reader = Files.newBufferedReader(table, StandardCharsets.UTF_8)) {
            if (!HEADER.equals(reader.readLine())) throw new IOException("Unexpected clusterProfiler 4.10.1 GSEA header");
            for (String line; (line = reader.readLine()) != null; ) {
                String[] row = line.split("\t", -1);
                if (row.length != 12) throw new IOException("Expected 12 GSEA fields at line " + (count + 2));
                String id = row[0], label = row[11];
                try {
                    int next = conditions.indexOf(label);
                    require(next >= 0 && next >= condition, "Unknown or out-of-order condition");
                    List<Gene> genes = input.rankings().get(label);
                    if (next != condition) {
                        condition = next;
                        reported.clear();
                        previous = null;
                        positions.clear();
                        // Preserve input order within ties. Repeated names have multiple ranked positions.
                        for (int i = 0; i < genes.size(); i++)
                            positions.computeIfAbsent(genes.get(i).id(), key -> new ArrayList<>()).add(i);
                    }
                    List<String> members = input.sets().get(id);
                    require(members != null && reported.add(id), "Unknown or repeated term in this condition");
                    require(id.equals(row[1]), "Description must equal ID without TERM2NAME");
                    previous = checkStatistics(row, previous);
                    checkWalks(row, genes, positions, members);
                    count++;
                } catch (IOException e) {
                    throw new IOException("GSEA line " + (count + 2) + " (" + label + ", " + id + "): "
                            + e.getMessage(), e);
                }
            }
        }
        return count;
    }

    private static Order checkStatistics(String[] row, Order previous) throws IOException {
        double es = number(row[3], "enrichmentScore"), nes = number(row[4], "NES");
        double p = number(row[5], "pvalue"), adjusted = number(row[6], "p.adjust");
        require(Math.abs(es) <= 1 + 2e-12 && Math.signum(es) == Math.signum(nes),
                "Invalid enrichment score or NES direction");
        // DOSE adjusts before filtering. The remaining rows alone cannot reconstruct the BH family.
        require(p > 0 && p <= .05 && adjusted > 0 && adjusted <= .05 && adjusted >= p * (1 - 2e-12),
                "Expected positive raw and BH-adjusted P-values at most 0.05, with adjusted >= raw");
        if (!row[7].equals("NA")) {
            double q = number(row[7], "qvalue");
            require(q >= 0 && q <= 1, "qvalue must be in [0,1] or NA");
        }
        double magnitude = Math.abs(nes);
        if (previous != null) {
            // DOSE orders by adjusted P then descending |NES|. On exact ties the multilevel
            // fgsea table already has data.table's C-locale pathway order.
            require(adjusted > previous.adjusted() || adjusted == previous.adjusted()
                    && (magnitude < previous.magnitude() || magnitude == previous.magnitude()
                    && Arrays.compareUnsigned(previous.id().getBytes(StandardCharsets.UTF_8),
                                              row[0].getBytes(StandardCharsets.UTF_8)) < 0),
                    "Incorrect adjusted P, absolute NES or pathway tie order");
        }
        return new Order(adjusted, magnitude, row[0]);
    }

    private static void checkWalks(String[] row, List<Gene> genes, Map<String,List<Integer>> positions,
                                   List<String> members) throws IOException {
        var first = new TreeSet<Integer>();
        var hits = new ArrayList<Integer>();
        for (String gene : members) {
            var matched = positions.get(gene);
            if (matched != null && first.add(matched.get(0))) hits.addAll(matched);
        }
        int m = first.size(), n = genes.size();
        require(m >= 10 && m <= 500 && m < n && number(row[2], "setSize") == m,
                "setSize differs from the eligible first-match overlap (10..500, less than ranking length)");
        double es = fgsea(genes, first);
        require(Math.abs(number(row[3], "enrichmentScore") - es) <= 2e-11,
                "enrichmentScore differs from the fgsea 1.28.0 raw-weight walk (expected " + es + ")");
        Collections.sort(hits);
        checkLeading(row, genes, hits, n - m);
    }

    // fgsea/R/fgsea.R: preparePathwaysAndStats, calcGseaStat. The exponent is one.
    // fgsea 1.28.0 uses unscaled doubles, one first match per symbol and indexed misses.
    private static double fgsea(List<Gene> genes, SortedSet<Integer> first) throws IOException {
        Sum total = new Sum(), prefix = new Sum();
        for (int i : first) total.add(Math.abs(genes.get(i).statistic()));
        double mass = total.value();
        require(Double.isFinite(mass), "Nonfinite fgsea hit weight");
        int m = first.size(), misses = genes.size() - m, j = 0;
        double max = Double.NEGATIVE_INFINITY, min = Double.POSITIVE_INFINITY;
        for (int i : first) {
            double weight = Math.abs(genes.get(i).statistic());
            prefix.add(weight);
            double top = (mass == 0 ? (j + 1.0) / m : prefix.value() / mass) - (double) (i - j) / misses;
            max = Math.max(max, top);
            min = Math.min(min, top - (mass == 0 ? 1.0 / m : weight / mass));
            j++;
        }
        return max == -min ? 0 : max > -min ? max : min;
    }

    // DOSE/R/gsea.R: gseaScores and leading_edge. DOSE includes every occurrence of
    // a matched name, but its miss increment still uses the unique intersection size.
    private static void checkLeading(String[] row, List<Gene> genes, List<Integer> hits, int misses)
            throws IOException {
        Sum total = new Sum(), hitSum = new Sum(), missSum = new Sum();
        for (int i : hits) total.add(Math.abs(genes.get(i).statistic()));
        double mass = total.value();
        require(mass > 0 && Double.isFinite(mass), "DOSE leading edge has zero or nonfinite hit weight");
        int n = genes.size(), h = hits.size();
        double max = Double.NEGATIVE_INFINITY, min = Double.POSITIVE_INFINITY;
        double hitMax = max, hitMin = min, step = 1.0 / misses;
        int atMax = 0, atMin = 0, firstMax = 0, firstMin = 0, j = 0;
        for (int i = 0; i < n; i++) {
            boolean selected = j < h && hits.get(j) == i;
            if (selected) hitSum.add(Math.abs(genes.get(i).statistic()) / mass);
            else missSum.add(step);
            double score = hitSum.value() - missSum.value();
            if (score > max) { max = score; atMax = i; }
            if (score < min) { min = score; atMin = i; }
            if (selected) {
                if (score > hitMax) { hitMax = score; firstMax = j; }
                if (score < hitMin) { hitMin = score; firstMin = j; }
                j++;
            }
        }
        // Equal absolute extrema select the minimum. Rank uses all positions, while
        // tags and core use only hit positions, and neither uses fgsea's leadingEdge.
        boolean positive = (Math.abs(max) > Math.abs(min) ? max : min) >= 0;
        int rank = positive ? atMax + 1 : n - atMin;
        require(number(row[8], "rank") == rank, "DOSE rank differs (expected " + rank + ")");
        double tags = (double) (positive ? firstMax + 1 : h - firstMin) / h;
        double fraction = (double) rank / n;
        double signal = tags * (1 - fraction) * ((double) n / (n - h));
        String leading = "tags=" + percent(tags) + ", list=" + percent(fraction) + ", signal=" + percent(signal);
        require(row[9].equals(leading), "DOSE leading_edge differs (expected " + leading + ")");
        // R's negative indexing -(1:(i-1)) excludes the first hit even for i=1.
        int start = positive ? 0 : Math.max(1, firstMin), end = positive ? firstMax + 1 : h;
        var core = new StringJoiner("/");
        for (int k = start; k < end; k++) core.add(genes.get(hits.get(k)).id());
        require(row[10].equals(core.toString()), "DOSE core_enrichment membership or order differs");
    }

    private static String percent(double value) {
        if (Double.isNaN(value)) return "NaN%";
        if (Double.isInfinite(value)) return "Inf%";
        return (long) Math.rint(100 * value) + "%";
    }

    // R accumulates sum/cumsum in long double and casts each exposed value to double.
    // Keep the low part and round it to the x86 extended significand's extra 11 bits.
    private static final class Sum {
        private double high, low;
        void add(double x) {
            double sum = high + x, delta = sum - high;
            double error = ((high - (sum - delta)) + (x - delta)) + low;
            double unit = Math.scalb(Math.ulp(sum), -11);
            if (error < 0 && sum == Math.scalb(1.0, Math.getExponent(sum))) unit *= .5;
            if (unit > 0) error = Math.rint(error / unit) * unit;
            high = sum + error;
            low = (sum - high) + error;
        }
        double value() { return high; }
    }

    private static double number(String raw, String field) throws IOException {
        require(NUMBER.matcher(raw).matches(), "Expected numeric " + field);
        double value = Double.parseDouble(raw);
        require(Double.isFinite(value), "Nonfinite " + field);
        return value;
    }

    private static void require(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }
}
