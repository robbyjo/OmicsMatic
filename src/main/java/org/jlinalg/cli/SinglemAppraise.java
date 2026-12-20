/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.textReader;

/** SingleM 0.18.0 binning statistics on prepared, already classified coverage rows. */
final class SinglemAppraise {
    private static final String[] DOMAINS = {"d__Archaea", "d__Bacteria"};
    private static final Pattern NUMBER = Pattern.compile(
            "\\+?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private final Map<String, int[]> panel = new LinkedHashMap<>();
    private final int[] sizes = new int[2];
    private final Map<String, Sample> samples = new LinkedHashMap<>();
    private final LinkedHashSet<String> order = new LinkedHashSet<>();
    private long input, unclassified, offTarget, binned, notFound;

    private SinglemAppraise() { }

    static long calculate(Path markers, Path counts, Path out, List<String> warnings) throws IOException {
        var run = new SinglemAppraise();
        run.readPanel(markers);
        run.readCounts(counts);
        return run.report(out, warnings);
    }

    private void readPanel(Path path) throws IOException {
        try (var in = textReader(path)) {
            if (!"marker\tdomain".equals(in.readLine()))
                throw new IOException("Expected marker and domain columns in the marker table.");
            long line = 1;
            for (String row; (row = in.readLine()) != null;) {
                line++;
                String[] f = row.split("\t", -1);
                if (f.length != 2 || !label(f[0]))
                    throw new IOException("Invalid marker table row on line " + line);
                int d = domain(f[1]);
                if (d < 0) throw new IOException("Expected d__Archaea or d__Bacteria on marker line " + line);
                int[] indices = panel.computeIfAbsent(f[0], k -> new int[]{-1, -1});
                if (indices[d] >= 0) throw new IOException("Duplicate marker/domain pair on line " + line);
                indices[d] = 0;
            }
        }
        // Package order is the first appearance of each marker, including dual-domain markers.
        for (int[] indices : panel.values())
            for (int d = 0; d < 2; d++)
                if (indices[d] >= 0) indices[d] = sizes[d]++;
        for (int d = 0; d < 2; d++)
            if (sizes[d] == 0) throw new IOException("Supply the complete marker panel. No targets for " + DOMAINS[d]);
    }

    private static int domain(String value) {
        return DOMAINS[0].equals(value) ? 0 : DOMAINS[1].equals(value) ? 1 : -1;
    }

    private static boolean invalidText(String s) {
        return s.chars().anyMatch(c -> Character.isISOControl(c) || c == '\ufffd' || c == '\ufeff'
                || c == '\u2028' || c == '\u2029');
    }

    private static boolean label(String s) {
        return !s.isBlank() && s.equals(s.strip()) && !invalidText(s);
    }

    private void readCounts(Path path) throws IOException {
        try (var in = textReader(path)) {
            if (!"sample\tmarker\ttaxonomy\tcoverage\tstatus".equals(in.readLine()))
                throw new IOException("Expected sample, marker, taxonomy, coverage and status columns.");
            for (String row; (row = in.readLine()) != null;) {
                input++;
                try {
                    accept(row.split("\t", -1));
                } catch (IOException ex) {
                    throw new IOException("Counts line " + (input + 1) + ". " + ex.getMessage(), ex);
                }
            }
        }
        // Appraiser lists samples with a hit first, then adds all remaining eligible samples.
        order.addAll(samples.keySet());
    }

    private void accept(String[] f) throws IOException {
        if (f.length != 5) throw new IOException("Expected five tab-separated fields.");
        if (!label(f[0]) || f[0].equals("total") || f[0].equals("average"))
            throw new IOException("Invalid or reserved sample label.");
        int[] indices = panel.get(f[1]);
        if (indices == null) throw new IOException("Unknown marker. Check the marker panel.");
        boolean found = switch (f[4]) {
            case "binned" -> true;
            case "not_found" -> false;
            default -> throw new IOException("Expected status binned or not_found.");
        };
        if (!NUMBER.matcher(f[3]).matches()) throw new IOException("Expected nonnegative decimal coverage.");
        double coverage = Double.parseDouble(f[3]);
        if (!Double.isFinite(coverage)) throw new IOException("Expected finite coverage.");

        // OtuTableCollection.exclude_off_target_hits uses a literal semicolon followed by a space.
        String taxonomy = f[2];
        if (taxonomy.isEmpty() || taxonomy.equals("Root") || taxonomy.equals("Root; ")) {
            unclassified++;
            return;
        }
        if (invalidText(taxonomy) || !taxonomy.startsWith("Root; d__"))
            throw new IOException("Expected taxonomy starting with Root; d__ followed by a domain.");
        int end = taxonomy.indexOf("; ", 6);
        String target = taxonomy.substring(6, end < 0 ? taxonomy.length() : end);
        int d = domain(target);
        if (d < 0 || indices[d] < 0) {
            offTarget++;
            return;
        }
        Sample sample = samples.computeIfAbsent(f[0], k -> new Sample(sizes));
        if (found) {
            binned++;
            order.add(f[0]);
        } else {
            notFound++;
        }
        double[] values = found ? sample.binned[d] : sample.notFound[d];
        values[indices[d]] += coverage;
        if (!Double.isFinite(values[indices[d]])) throw new IOException("Marker coverage overflow.");
    }

    private static final class Sample {
        final double[][] binned, notFound;

        Sample(int[] sizes) {
            binned = new double[][]{new double[sizes[0]], new double[sizes[1]]};
            notFound = new double[][]{new double[sizes[0]], new double[sizes[1]]};
        }
    }

    // NumPy's double-precision pairwise reduction uses eight lanes and recursive 128-value blocks.
    private static double sum(double[] x, int offset, int n) {
        if (n < 8) {
            double total = -0.0;
            for (int i = 0; i < n; i++) total += x[offset + i];
            return total;
        }
        if (n > 128) {
            int left = (n / 2) & ~7;
            return sum(x, offset, left) + sum(x, offset + left, n - left);
        }
        double[] lane = Arrays.copyOfRange(x, offset, offset + 8);
        int i = 8;
        for (; i + 8 <= n; i += 8)
            for (int j = 0; j < 8; j++) lane[j] += x[offset + i + j];
        double total = ((lane[0] + lane[1]) + (lane[2] + lane[3])) + ((lane[4] + lane[5]) + (lane[6] + lane[7]));
        for (; i < n; i++) total += x[offset + i];
        return total;
    }

    private static BigInteger estimate(double[] values) throws IOException {
        int cut = (int) (values.length * 0.1);
        if (cut != 0) Arrays.sort(values);
        int n = values.length - 2 * cut;
        double mean = sum(values, cut, n) / n;
        if (!Double.isFinite(mean)) throw new IOException("Nonfinite mean coverage. Check coverage magnitudes.");
        return new BigDecimal(Math.rint(mean)).toBigIntegerExact();
    }

    // Python %2.1f rounds the actual binary value to nearest, ties to even.
    private static String fixed(double x) {
        return Double.isNaN(x) ? "nan" : new BigDecimal(x).setScale(1, RoundingMode.HALF_EVEN).toPlainString();
    }

    static String percent(BigInteger yes, BigInteger no) throws IOException {
        return fixed(DomainTotals.fraction(yes, no) * 100);
    }

    private static final class DomainTotals {
        BigInteger binned = BigInteger.ZERO, notFound = BigInteger.ZERO;
        long positive;
        double fractions;

        private static double fraction(BigInteger yes, BigInteger no) throws IOException {
            double total = yes.add(no).doubleValue();
            if (!Double.isFinite(total)) throw new IOException("Coverage total overflow. Check coverage magnitudes.");
            return total == 0 ? 0.0 : yes.doubleValue() / total;
        }

        boolean add(Writer out, String sample, int d, BigInteger yes, BigInteger no) throws IOException {
            binned = binned.add(yes);
            notFound = notFound.add(no);
            double ratio = fraction(yes, no);
            out.write(sample + "\t" + DOMAINS[d] + "\t" + yes + "\t" + no + "\t" + fixed(ratio * 100) + "\n");
            if (yes.signum() == 0 && no.signum() == 0) return false;
            positive++;
            fractions += ratio; // Python 3.11 sum, in appraisal order
            return true;
        }

        void finish(Writer out, int d, int count) throws IOException {
            out.write("total\t" + DOMAINS[d] + "\t" + binned + "\t" + notFound + "\t"
                    + fixed(fraction(binned, notFound) * 100) + "\n");
            // Empty means intentionally produce nan. Only percentage means omit zero denominators.
            out.write("average\t" + DOMAINS[d] + "\t" + fixed(binned.doubleValue() / count) + "\t"
                    + fixed(notFound.doubleValue() / count) + "\t" + fixed(fractions / positive * 100) + "\n");
        }
    }

    private long report(Path out, List<String> warnings) throws IOException {
        DomainTotals[] totals = {new DomainTotals(), new DomainTotals()};
        long positive = 0;
        try (var writer = Files.newBufferedWriter(out.resolve("appraisal.tsv"), StandardOpenOption.CREATE_NEW)) {
            writer.write("sample\tdomain\tnum_binned\tnum_not_found\tpercent_binned\n");
            for (String name : order) {
                Sample sample = samples.get(name);
                boolean any = false;
                for (int d = 0; d < 2; d++)
                    any |= totals[d].add(writer, name, d, estimate(sample.binned[d]), estimate(sample.notFound[d]));
                if (any) positive++;
            }
            for (int d = 0; d < 2; d++) totals[d].finish(writer, d, order.size());
        }
        long zero = 2L * order.size() - totals[0].positive - totals[1].positive;
        String summary = "metric\tvalue\nmarkers\t" + panel.size() + "\nmarker_domain_pairs\t" + (sizes[0] + sizes[1])
                + "\narchaea_markers\t" + sizes[0] + "\nbacteria_markers\t" + sizes[1]
                + "\ninput_rows\t" + input + "\nunclassified_rows\t" + unclassified + "\noff_target_rows\t" + offTarget
                + "\nretained_rows\t" + (binned + notFound) + "\nbinned_rows\t" + binned + "\nnot_found_rows\t" + notFound
                + "\nsamples\t" + order.size() + "\npositive_samples\t" + positive + "\nzero_denominators\t" + zero
                + "\narchaea_percent_samples\t" + totals[0].positive + "\nbacteria_percent_samples\t" + totals[1].positive + "\n";
        Files.writeString(out.resolve("summary.tsv"), summary, StandardOpenOption.CREATE_NEW);
        if (unclassified > 0) warnings.add(unclassified + " unclassified rows excluded. Check empty or root-only taxonomy.");
        if (offTarget > 0) warnings.add(offTarget + " off-target rows excluded. Verify marker domains.");
        if (zero > 0) warnings.add(zero + " sample/domain pairs have zero denominators. Their 0.0 percentages "
                + "are omitted from percentage means. A mean with no contributing samples is nan.");
        if (positive == 0) warnings.add("NO_RESULT. No positive rounded totals. Check taxonomy, the full marker panel "
                + "and coverage before interpreting the summary. Empty averages are nan.");
        return positive;
    }
}
