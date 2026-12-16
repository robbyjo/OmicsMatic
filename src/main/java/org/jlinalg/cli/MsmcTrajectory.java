/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Scale the piecewise coalescence rates reported by MSMC and MSMC2. */
final class MsmcTrajectory {
    private MsmcTrajectory() {}

    static final String HELP = """
            msmc trajectory --input ESTIMATE.final.txt --mu PER_BASE_PER_GENERATION
                --generation-years YEARS --out NEW_DIRECTORY
                [--within0 POP0.final.txt --within1 POP1.final.txt] [--sample-age-years AGE_BP]
            A one-rate input gives a diploid population-size trajectory. A two-population
            MSMC table gives both sizes and the relative cross-coalescence rate. For three
            MSMC2 estimates, pass the cross run as --input and supply both within runs.
            For one population, an explicit sample age adds calendar years before present.
            Outputs trajectory.tsv and, for three inputs, combined.final.txt.
            """;
    private static final List<String> TIME = List.of("time_index", "left_time_boundary", "right_time_boundary");
    private static final List<String> TWO_POPULATIONS = List.of("lambda_00", "lambda_01", "lambda_11");

    private record Epoch(int index, double left, double right, double rate0, double cross, double rate1) {}
    private record Table(boolean paired, List<Epoch> epochs) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return args.length < 2 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "mu", "generation-years", "within0", "within1", "sample-age-years", "out"));
            return VariantScoreAnalysis.execute("MSMC", "trajectory", options, out, err, (work, manifest, warnings) -> {
                double mu = scale(options, "mu");
                double years = scale(options, "generation-years");
                if (options.containsKey("within0") != options.containsKey("within1"))
                    throw new IOException("Supply both within-population estimates with the cross estimate");
                Table result = read(options, "input", manifest);
                if (options.containsKey("within0")) {
                    Table first = read(options, "within0", manifest);
                    Table second = read(options, "within1", manifest);
                    result = combine(result, first, second);
                    writeCombined(work.resolve("combined.final.txt"), result);
                }
                manifest.put("mutation_rate_per_base_per_generation", mu);
                manifest.put("years_per_generation", years);
                manifest.put("intervals", result.epochs.size());
                manifest.put("populations", result.paired ? 2 : 1);
                Double age = null;
                if (options.containsKey("sample-age-years")) {
                    if (result.paired) throw new IOException("Use --sample-age-years only for a single population sampled at a common age");
                    age = value(options.get("sample-age-years"), false);
                    manifest.put("sample_age_years_before_present", age);
                }
                writeScaled(work.resolve("trajectory.tsv"), result, mu, years, age, warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See msmc trajectory --help.");
            return 2;
        }
    }

    private static double scale(Map<String,String> options, String name) throws IOException {
        double n = Double.parseDouble(FollowupSupport.required(options, name));
        if (!Double.isFinite(n) || n <= 0) throw new IOException("--" + name + " must be finite and positive");
        return n;
    }

    private static Table read(Map<String,String> options, String key, Map<String,Object> manifest) throws IOException {
        Path file = Path.of(FollowupSupport.required(options, key));
        try (var reader = FollowupSupport.textReader(file)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty --" + key + " rate table");
            List<String> columns = Arrays.asList(header.strip().split("\\s+"));
            if (columns.size() < 4 || !columns.subList(0, 3).equals(TIME))
                throw new IOException("Expected time_index and both scaled time boundaries in --" + key);
            var rates = columns.subList(3, columns.size());
            boolean paired = rates.equals(TWO_POPULATIONS);
            if (!paired && !rates.equals(List.of("lambda")) && !rates.equals(List.of("lambda_00")))
                throw new IOException("Expected one rate or lambda_00, lambda_01, lambda_11 in --" + key);
            List<Epoch> rows = new ArrayList<>();
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+");
                if (fields.length != columns.size()) throw new IOException("Incomplete or extra columns in --" + key + " at interval " + rows.size());
                int index = rows.size();
                if (Integer.parseInt(fields[0]) != index) throw new IOException("Expected zero-based interval " + index + " in --" + key);
                double left = value(fields[1], false);
                double right = value(fields[2], true);
                if (!(right > left) || (index > 0 && left != rows.get(index - 1).right))
                    throw new IOException("Noncontiguous or nonincreasing boundaries at interval " + index + " in --" + key);
                rows.add(new Epoch(index, left, right, value(fields[3], false),
                        paired ? value(fields[4], false) : Double.NaN, paired ? value(fields[5], false) : Double.NaN));
            }
            if (rows.isEmpty()) throw new IOException("No rate estimates in --" + key);
            manifest.put(key + "_sha256", FollowupSupport.hash(file));
            return new Table(paired, rows);
        }
    }

    private static double value(String field, boolean allowOpen) throws IOException {
        if (allowOpen && (field.equalsIgnoreCase("inf") || field.equalsIgnoreCase("+inf") || field.equalsIgnoreCase("infinity")))
            return Double.POSITIVE_INFINITY;
        double number = Double.parseDouble(field);
        if (!Double.isFinite(number) || number < 0) throw new IOException("Invalid time boundary or estimated coalescence rate " + field);
        return number == 0 ? 0 : number;
    }

    /** The original combineCrossCoal.py samples ten equally spaced left endpoints in each closed-width interval. */
    private static Table combine(Table cross, Table a, Table b) throws IOException {
        if (cross.paired || a.paired || b.paired) throw new IOException("Combining requires three single-rate estimate files");
        List<Epoch> result = new ArrayList<>();
        for (Epoch row : cross.epochs) {
            result.add(new Epoch(row.index, row.left, row.right, average(a, row), row.rate0, average(b, row)));
        }
        return new Table(true, result);
    }

    private static double average(Table within, Epoch cross) throws IOException {
        List<Epoch> rows = within.epochs;
        if (Double.isInfinite(cross.right)) return rows.get(rows.size() - 1).rate0;
        double rate = 0;
        for (int j = 0; j < 10; j++) {
            double t = cross.left + (j / 10.0) * (cross.right - cross.left);
            int lo = 0, hi = rows.size();
            while (lo < hi) {
                int mid = lo + (hi - lo) / 2;
                if (t < rows.get(mid).right) hi = mid;
                else lo = mid + 1;
            }
            if (lo == rows.size() || t < rows.get(lo).left)
                throw new IOException("Within-population table does not cover scaled time " + t + " in cross interval " + cross.index);
            rate += rows.get(lo).rate0 / 10.0;
        }
        return rate;
    }

    private static void writeCombined(Path file, Table table) throws IOException {
        try (var out = Files.newBufferedWriter(file)) {
            out.write(String.join("\t", TIME) + "\t" + String.join("\t", TWO_POPULATIONS) + "\n");
            for (Epoch row : table.epochs) {
                out.write(row.index + "\t" + row.left + "\t" + boundary(row.right) + "\t" +
                        row.rate0 + "\t" + row.cross + "\t" + row.rate1 + "\n");
            }
        }
    }

    private static String boundary(double value) {
        return Double.isInfinite(value) ? "inf" : Double.toString(value);
    }

    private static String scaledTime(double scaled, double mu, double multiplier) throws IOException {
        if (Double.isInfinite(scaled)) return "inf";
        double value = scaled * multiplier / mu;
        if (!Double.isFinite(value)) throw new IOException("Scaled time exceeds numeric range. Check both calibration values");
        return Double.toString(value);
    }

    private static String calendarTime(double scaled, double mu, double years, double age) throws IOException {
        if (Double.isInfinite(scaled)) return "inf";
        double bp = scaled * years / mu + age;
        if (!Double.isFinite(bp)) throw new IOException("Calendar time exceeds numeric range. Check the sample age and calibration");
        return Double.toString(bp);
    }

    private static String size(double rate, double mu) throws IOException {
        if (rate == 0) return "NA";
        double ne = (1.0 / rate) / (2.0 * mu);
        if (!Double.isFinite(ne) || ne == 0) throw new IOException("Effective size exceeds numeric range. Check rates and --mu");
        return Double.toString(ne);
    }

    private static void writeScaled(Path file, Table table, double mu, double years, Double age, List<String> warnings) throws IOException {
        int zeroIntervals = 0;
        try (BufferedWriter out = Files.newBufferedWriter(file)) {
            out.write("time_index\tleft_generations\tright_generations\tleft_years\tright_years\tlambda_00\tne_0");
            if (age != null) out.write("\tleft_years_bp\tright_years_bp");
            if (table.paired) out.write("\tlambda_01\tlambda_11\tne_1\trelative_cross_coalescence");
            out.write('\n');
            for (Epoch r : table.epochs) {
                if (r.rate0 == 0 || (table.paired && r.rate1 == 0)) zeroIntervals++;
                out.write(r.index + "\t" + scaledTime(r.left, mu, 1) + "\t" + scaledTime(r.right, mu, 1) + "\t" +
                        scaledTime(r.left, mu, years) + "\t" + scaledTime(r.right, mu, years) + "\t" + r.rate0 + "\t" + size(r.rate0, mu));
                if (age != null) {
                    out.write("\t" + calendarTime(r.left, mu, years, age) + "\t" + calendarTime(r.right, mu, years, age));
                }
                if (table.paired) {
                    String relative = "NA";
                    if (r.rate0 != 0 || r.rate1 != 0) {
                        double denominator = r.rate0 + r.rate1;
                        double ratio = 2.0 * r.cross / denominator;
                        if (Double.isInfinite(denominator) || Double.isInfinite(2.0 * r.cross)) {
                            double largest = Math.max(r.rate0, r.rate1);
                            ratio = (r.cross / largest) / ((r.rate0 / largest + r.rate1 / largest) / 2.0);
                        }
                        if (!Double.isFinite(ratio)) throw new IOException("Relative rate exceeds numeric range at interval " + r.index);
                        relative = Double.toString(ratio);
                    }
                    out.write("\t" + r.cross + "\t" + r.rate1 + "\t" + size(r.rate1, mu) + "\t" + relative);
                }
                out.write('\n');
            }
        }
        if (zeroIntervals > 0) warnings.add("Zero within-population coalescence rates in " + zeroIntervals +
                " intervals. Effective size for those rates has no finite estimate (NA). Relative rate is NA when both within rates are zero.");
    }
}
