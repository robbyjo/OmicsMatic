/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.LipidHeatmapCli.decimal;

/** Descriptive relationships between complete, allele-oriented SNP effect profiles. */
final class LipidProfiles {
    private record Row(String id, String[] input, double[] unit) {}
    private record Label(String region, int priority) {}
    private record Match(double r, boolean similar) {}
    private final List<Row> rows = new ArrayList<>();
    private final Map<String,Label> labels = new HashMap<>();
    private List<String> columns;
    private boolean prioritize;
    private int constant, boundaries;

    private LipidProfiles() {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var profiles = new LipidProfiles();
        Pin file = input(opts, "input");
        manifest.put("input_sha256", file.sha256());
        Set<String> ids = LipidHeatmapCli.scale(file.path(), dir, manifest, profiles);
        file.check();
        if (opts.containsKey("regions")) {
            Pin map = input(opts, "regions");
            profiles.readMap(map.path(), ids);
            map.check();
            manifest.put("regions_sha256", map.sha256());
        }
        profiles.write(dir, manifest, warnings);
    }

    void header(List<String> columns) throws IOException {
        if (columns.size() < 4) throw new IOException("Supply at least three traits including ApoB");
        this.columns = List.copyOf(columns);
    }

    void add(CSVRecord row, double sign) throws IOException {
        int n = rows.size() + 1;
        int traits = columns.size() - 1;
        if (n > 2_000 || (long)n * traits > 2_000_000)
            throw new IOException("Reduce the profile table to at most 2000 SNPs and 2000000 SNP-trait values");
        String[] raw = new String[columns.size()];
        for (int i = 0; i < raw.length; ++i) raw[i] = row.get(i);
        double[] unit = center(raw, sign);
        if (unit == null) constant++;
        rows.add(new Row(raw[0], raw, unit));
    }

    // Pearson r is invariant to a positive row scale. Subtract the origin in
    // decimal before division so a large shared offset cannot erase small differences.
    private static double[] center(String[] raw, double sign) {
        var offsets = new BigDecimal[raw.length - 1];
        BigDecimal first = decimal(raw[1]);
        BigDecimal largest = BigDecimal.ZERO;
        for (int i = 0; i < offsets.length; ++i) {
            offsets[i] = decimal(raw[i + 1]).subtract(first);
            largest = largest.max(offsets[i].abs());
        }
        if (largest.signum() == 0) return null;
        double[] values = new double[offsets.length];
        for (int i = 0; i < values.length; i++)
            values[i] = sign * offsets[i].divide(largest, MathContext.DECIMAL128).doubleValue();
        double mean = Arrays.stream(values).average().orElseThrow();
        for (int i = 0; i < values.length; i++) values[i] -= mean;
        double norm = Math.sqrt(dot(values, values));
        for (int i = 0; i < values.length; i++) values[i] /= norm;
        return values;
    }

    private static double dot(double[] x, double[] y) {
        double sum = 0, correction = 0;
        for (int i = 0; i < x.length; ++i) {
            double term = x[i] * y[i] - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
        return sum;
    }

    private void readMap(Path file, Set<String> ids) throws IOException {
        var ranks = new HashSet<Label>();
        try (var table = open(file, "SNP", "region")) {
            prioritize = table.getHeaderNames().equals(List.of("SNP", "region", "priority"));
            if (!prioritize && !table.getHeaderNames().equals(List.of("SNP", "region")))
                throw new IOException("Use SNP, region and optionally priority in that order");
            for (var row : table) {
                String id = field(row, "SNP");
                String region = LipidHeatmapCli.identifier(field(row, "region"), "region");
                Label label = new Label(region, prioritize ? positive(field(row, "priority"), "priority") : 0);
                if (!ids.contains(id) || labels.putIfAbsent(id, label) != null)
                    throw new IOException("Unknown or repeated SNP in the region map at " + id);
                if (prioritize && !ranks.add(label))
                    throw new IOException("Use a unique priority within region " + region);
            }
        }
        for (var row : rows)
            if (!labels.containsKey(row.id)) throw new IOException("Missing region for " + row.id);
        if (prioritize && constant > 0)
            throw new IOException("Constant profiles have undefined correlations. Review without priority first");
    }

    private Match compare(Row left, Row right) {
        if (left.unit == null || right.unit == null) return new Match(Double.NaN, false);
        double r = Math.max(-1, Math.min(1, dot(left.unit, right.unit)));
        if (Math.abs(r - .5) > 1e-12) return new Match(r, r > .5);
        // At the strict boundary compare 4 Sxy^2 with Sxx Syy without square roots.
        // Only positive correlations reach this branch. Row scaling cancels.
        int sign = compareHalf(left.input, right.input);
        return new Match(sign == 0 ? .5 : r, sign > 0);
    }

    private static int compareHalf(String[] x, String[] y) {
        BigDecimal a = BigDecimal.ZERO, b = a, aa = a, bb = a, ab = a;
        for (int i = 1; i < x.length; ++i) {
            BigDecimal u = decimal(x[i]);
            BigDecimal v = decimal(y[i]);
            a = a.add(u);
            b = b.add(v);
            aa = aa.add(u.multiply(u));
            bb = bb.add(v.multiply(v));
            ab = ab.add(u.multiply(v));
        }
        BigDecimal n = BigDecimal.valueOf(x.length - 1);
        BigDecimal cross = n.multiply(ab).subtract(a.multiply(b));
        return cross.pow(2).multiply(BigDecimal.valueOf(4)).compareTo(
                n.multiply(aa).subtract(a.pow(2)).multiply(n.multiply(bb).subtract(b.pow(2))));
    }

    private void write(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = rows.size();
        int traits = columns.size() - 1;
        int comparable = 0, similar = 0, same = 0, candidates = 0;
        var absent = new Label("NA", 0);
        try (var pairs = output(dir, "profiles.tsv", "SNP1", "SNP2", "traits", "pearson",
                "similar", "region1", "region2", "status")) {
            for (int i = 0; i < n; ++i) {
                Row left = rows.get(i);
                Label a = labels.getOrDefault(left.id, absent);
                for (int j = i + 1; j < n; ++j) {
                    Row right = rows.get(j);
                    Label b = labels.getOrDefault(right.id, absent);
                    Match match = compare(left, right);
                    boolean defined = Double.isFinite(match.r);
                    String status;
                    if (!defined) {
                        status = "CONSTANT";
                    } else {
                        comparable++;
                        if (match.similar) similar++;
                        if (Math.abs(match.r - .5) <= 1e-12) boundaries++;
                        if (labels.isEmpty()) status = "NO_REGION_MAP";
                        else if (!a.region.equals(b.region)) status = "DIFFERENT_REGION";
                        else {
                            same++;
                            if (match.similar) candidates++;
                            status = match.similar ? "SIMILAR" : "NOT_SIMILAR";
                        }
                    }
                    pairs.printRecord(left.id, right.id, traits, defined ? match.r : "NA",
                            defined ? match.similar : "NA", a.region, b.region, status);
                }
            }
        }
        manifest.put("pairs", n * (n - 1) / 2);
        manifest.put("defined_pairs", comparable);
        manifest.put("signed_r_above_half", similar);
        manifest.put("near_boundary_pairs", boundaries);
        if (!labels.isEmpty()) {
            manifest.put("defined_within_region_pairs", same);
            manifest.put("similar_within_region_pairs", candidates);
        }
        warnings.add("Compare complete, consistently aligned effect profiles only. "
                + "Reporting significant associations alone can bias the comparison. "
                + "Signed Pearson r across traits is descriptive and does not measure linkage disequilibrium.");
        if (constant != 0) warnings.add("Found " + constant + " constant profiles"
                + ". Their correlations are undefined. Inspect the scaled values and trait coverage.");
        if (boundaries != 0) warnings.add("Review " + boundaries
                + " comparisons near r = 0.5. The similar flag uses the decimal inputs. Rounded r can display as 0.5 on either side.");
        if (prioritize) {
            int retained = select(dir);
            manifest.put("retained", retained);
            warnings.add("Selection used the supplied priority within each region. "
                    + "Check decisions.tsv before using selected.tsv. Similarity is not transitive.");
            if (retained < 2) warnings.add("Only one SNP remains. Clustering requires at least two.");
        } else warnings.add("No SNPs removed. To select representatives, specify a priority within each region.");
    }

    private int select(Path dir) throws IOException {
        var order = new ArrayList<>(rows);
        order.sort(Comparator.comparingInt(row -> labels.get(row.id).priority));
        var kept = new HashMap<String,List<Row>>();
        var excludedBy = new HashMap<String,Row>();
        for (Row row : order) {
            var group = kept.computeIfAbsent(labels.get(row.id).region, k -> new ArrayList<>());
            for (Row other : group) {
                if (compare(row, other).similar) {
                    excludedBy.put(row.id, other);
                    break;
                }
            }
            if (!excludedBy.containsKey(row.id)) group.add(row);
        }
        try (var decisions = output(dir, "decisions.tsv", "SNP", "region", "priority", "decision",
                        "representative", "pearson");
             var selected = output(dir, "selected.tsv", columns.toArray(String[]::new))) {
            for (Row row : rows) {
                Label label = labels.get(row.id);
                Row other = excludedBy.get(row.id);
                if (other == null) {
                    selected.printRecord((Object[]) row.input);
                    decisions.printRecord(row.id, label.region, label.priority, "KEEP", row.id, "NA");
                } else {
                    decisions.printRecord(row.id, label.region, label.priority, "DROP", other.id, compare(row, other).r);
                }
            }
        }
        return rows.size() - excludedBy.size();
    }
}
