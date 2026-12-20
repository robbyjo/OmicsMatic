/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/**
 * P209, sdtemple/isweep bd4af8e1, papers/mult-test-paper/interpolate-genetic-map.py.
 * Optionally applies the subsequent telocut-map.py selection on the generated grid.
 */
final class PandasMap {
    private static final int MAX_LINE = 16_384;
    private static final int MAX_CHROMOSOMES = 4_096;
    private static final int MAX_KNOTS = 2_000_000;
    private static final int MAX_ROWS = 10_000_000;
    private static final Pattern DECIMAL = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private PandasMap() {}
    private record Knot(double cm, double bp) {}
    private record Grid(String chrom, List<Knot> knots, double first, double delta, int count) {}

    static void calculate(Map<String,String> options, Path dir, Map<String,Object> manifest,
                          List<String> warnings) throws Exception {
        Path path = Path.of(FollowupSupport.required(options, "map"));
        double step = decimal(options.getOrDefault("step", "0.02"), "--step");
        if (step <= 0) throw new IllegalArgumentException("--step must be positive in cM");
        boolean trim = options.containsKey("telocut");
        double cut = decimal(options.getOrDefault("telocut", "0"), "--telocut");
        if (cut < 0) throw new IllegalArgumentException("--telocut must be nonnegative in cM");
        var chromosomes = read(path);
        var grids = new ArrayList<Grid>();
        int knots = 0, empty = 0, rows = 0;
        long maxBytes = 0;
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (var entry : chromosomes.entrySet()) {
            Grid grid = plan(entry.getKey(), entry.getValue(), step, MAX_ROWS - rows);
            knots += grid.knots.size();
            rows += grid.count;
            if (grid.count == 0) empty++;
            else {
                min = Math.min(min, grid.first);
                max = Math.max(max, grid.first + (grid.count - 1) * grid.delta);
            }
            // Two finite binary64 fields and TSV separators fit within 60 bytes.
            maxBytes += (grid.chrom.getBytes(StandardCharsets.UTF_8).length + 60L) * grid.count;
            if (maxBytes > 1_000_000_000L)
                throw new IOException("Map output may exceed 1 GB. Increase --step or process fewer chromosomes.");
            grids.add(grid);
        }
        // telocut-map.py takes global extrema after interpolation and concatenation,
        // not per-chromosome extrema or bounds from the original input knots.
        if (trim && grids.size() > 1)
            warnings.add("--telocut uses global cM bounds across chromosomes. Supply each chromosome separately for independent trimming.");
        int emitted = 0;
        try (var out = Files.newBufferedWriter(dir.resolve("map.tsv"), StandardCharsets.UTF_8,
                StandardOpenOption.CREATE_NEW)) {
            out.write("chrom\trsid\tcm\tbp\n");
            for (Grid grid : grids) emitted += write(grid, out, min + cut, max - cut);
        }
        if (empty > 0) warnings.add(empty + " chromosome(s) have no interior grid points. "
                + "Check --step and the cM span of each chromosome.");
        if (rows > 0 && emitted == 0)
            warnings.add("No focal points remain after --telocut. Check the requested cM cut against the generated grid.");
        manifest.put("step_cm", step);
        if (trim) manifest.put("telocut_cm", cut);
        manifest.put("input_rows", knots);
        manifest.put("chromosomes", grids.size());
        manifest.put("empty_chromosomes", empty);
        manifest.put("grid_rows", rows);
        manifest.put("output_rows", emitted);
    }

    private static Map<String,List<Knot>> read(Path path) throws IOException {
        var groups = new LinkedHashMap<String,List<Knot>>();
        try (var in = FollowupSupport.textReader(path)) {
            int line = 0;
            for (String row; (row = readLine(in)) != null;) {
                if (++line > MAX_KNOTS)
                    throw new IOException("Map exceeds " + MAX_KNOTS + " lines. Process fewer chromosomes at once.");
                if (row.isEmpty()) continue;
                String[] fields = row.split("\t", -1);
                if (fields.length != 4 || row.indexOf('\uFFFD') >= 0)
                    throw new IOException("Expected headerless UTF-8 TSV chrom, rsid, cm, bp at line " + line);
                String chrom = fields[0];
                if (chrom.isBlank() || !chrom.equals(chrom.strip()) || chrom.length() > 256
                        || chrom.indexOf('"') >= 0 || chrom.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Expected a literal chromosome label without padding or controls at line " + line);
                List<Knot> knots = groups.computeIfAbsent(chrom, key -> new ArrayList<>());
                if (groups.size() > MAX_CHROMOSOMES)
                    throw new IOException("Map exceeds " + MAX_CHROMOSOMES + " chromosomes");
                knots.add(new Knot(decimal(fields[2], "cm at line " + line), decimal(fields[3], "bp at line " + line)));
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply a nonempty headerless map with chrom, rsid, cm and bp");
        return groups;
    }

    // Bound the decompressed line before allocation, including for gzip inputs.
    private static String readLine(BufferedReader in) throws IOException {
        var text = new StringBuilder();
        for (int c; (c = in.read()) >= 0;) {
            if (c == '\n') return text.toString();
            if (c == '\r') {
                in.mark(1);
                if (in.read() != '\n') in.reset();
                return text.toString();
            }
            if (text.length() == MAX_LINE) throw new IOException("Map line exceeds " + MAX_LINE + " characters");
            text.append((char) c);
        }
        return text.isEmpty() ? null : text.toString();
    }

    private static double decimal(String field, String where) throws IOException {
        if (DECIMAL.matcher(field).matches()) {
            double value = Double.parseDouble(field);
            if (Double.isFinite(value)) return value;
        }
        throw new IOException("Expected a finite decimal for " + where);
    }

    private static Grid plan(String chrom, List<Knot> knots, double step, int remaining) throws IOException {
        // interp1d defaults to assume_sorted=False. Duplicate abscissas are undefined.
        knots.sort(Comparator.comparingDouble(Knot::cm));
        for (int k = 1; k < knots.size(); k++)
            if (knots.get(k - 1).cm == knots.get(k).cm)
                throw new IOException("Duplicate cM coordinate on " + chrom + ". Supply unique interpolation knots.");
        double min = knots.get(0).cm, max = knots.get(knots.size() - 1).cm;
        double first = min + step, stop = max - step;
        if (!Double.isFinite(first) || !Double.isFinite(stop))
            throw new IOException("Map bounds overflow on " + chrom + ". Check the cM scale and --step.");
        if (first >= stop) return new Grid(chrom, knots, first, step, 0);
        // NumPy arange computes length with the requested step, but fills using
        // the representable difference of the first two values. Do not accumulate
        // additions or discard the final value by comparing it with stop again.
        double count = Math.ceil((stop - first) / step);
        if (count > remaining)
            throw new IOException("Grid exceeds " + MAX_ROWS + " rows. Increase --step or split the chromosome set.");
        double delta = (first + step) - first;
        if (first <= min || stop >= max || !(delta > 0) || !Double.isFinite(delta))
            throw new IOException("The cM step cannot advance at this coordinate scale on " + chrom);
        return new Grid(chrom, knots, first, delta, (int) count);
    }

    private static int write(Grid grid, BufferedWriter out, double min, double max) throws IOException {
        int left = 0, emitted = 0;
        List<Knot> knots = grid.knots;
        double previous = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < grid.count; i++) {
            double cm = grid.first + i * grid.delta;
            if (!(cm > previous) || cm > knots.get(knots.size() - 1).cm)
                throw new IOException("Unrepresentable focal grid on " + grid.chrom + ". Increase --step.");
            previous = cm;
            while (left + 1 < knots.size() && knots.get(left + 1).cm <= cm) left++;
            Knot a = knots.get(left);
            double bp = a.bp;
            if (cm != a.cm) {
                Knot b = knots.get(left + 1);
                double slope = (b.bp - a.bp) / (b.cm - a.cm);
                bp = slope * (cm - a.cm) + a.bp;
                if (!Double.isFinite(bp))
                    throw new IOException("Nonfinite interpolated bp on " + grid.chrom + ". Check map coordinates.");
            }
            if (cm >= min && cm <= max) {
                out.write(grid.chrom + "\t.\t" + format(cm) + "\t" + format(bp) + "\n");
                emitted++;
            }
        }
        return emitted;
    }

    // Match the decimal/exponent thresholds used for floating-point columns in to_csv.
    private static String format(double x) {
        String text = Double.toString(x);
        int e = text.indexOf('E');
        if (e < 0) return text;
        int power = Integer.parseInt(text.substring(e + 1));
        if (power >= -4 && power < 16) {
            String plain = BigDecimal.valueOf(x).toPlainString();
            return plain.indexOf('.') < 0 ? plain + ".0" : plain;
        }
        String mantissa = text.substring(0, e);
        if (mantissa.endsWith(".0")) mantissa = mantissa.substring(0, mantissa.length() - 2);
        return mantissa + "e" + (power < 0 ? "-" : "+") + (Math.abs(power) < 10 ? "0" : "") + Math.abs(power);
    }
}
