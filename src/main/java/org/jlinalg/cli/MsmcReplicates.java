/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Summarize independently fitted trajectories within named replicate ensembles. */
final class MsmcReplicates {
    private MsmcReplicates() {}
    static final String HELP = """
            msmc replicates --input CURVES.tsv --metric ne_0|ne_1|relative_cross_coalescence --out NEW_DIRECTORY
                [--coordinate left|midpoint] [--alignment exact|index] [--times YEARS.tsv]
                [--crossing bracket|linear]
            Supply group, replicate, trajectory columns (paths to msmc trajectory outputs), or
            group, replicate, time_years, value columns. All input tables are tab-separated.
            By default, times must match within an ensemble. Use --alignment index --coordinate
            midpoint for the mean age and response at each finite fitted interval. Alternatively,
            --times requests linear interpolation within bounds at explicitly listed times.
            summary.tsv reports mean and sample SEM per group. crossings.tsv reports distinct
            replicate-level rCCR results at 0.5 and 0.9. See docs/literature/msmc2/REPLICATES.md.
            """;

    private record Point(double time, double value) {}
    private record Hit(double lower, double upper, double time, String status) {}
    private record Crossing(String status, int candidates, double lower, double upper, double time) {}
    private static final double NA = Double.NaN;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return args.length < 2 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "metric", "coordinate", "alignment", "times", "crossing", "out"));
            return VariantScoreAnalysis.execute("MSMC", "replicates", options, out, err, (work, manifest, warnings) -> {
                Path input = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
                String metric = choice(FollowupSupport.required(options, "metric"), "metric", "ne_0", "ne_1", "relative_cross_coalescence");
                boolean rccr = metric.equals("relative_cross_coalescence");
                boolean midpoint = choice(options.getOrDefault("coordinate", "left"), "coordinate", "left", "midpoint").equals("midpoint");
                boolean byIndex = choice(options.getOrDefault("alignment", "exact"), "alignment", "exact", "index").equals("index");
                boolean linear = choice(options.getOrDefault("crossing", "bracket"), "crossing", "bracket", "linear").equals("linear");
                if (!rccr && options.containsKey("crossing")) throw new IOException("--crossing applies to relative_cross_coalescence");
                if (byIndex && options.containsKey("times")) throw new IOException("Choose either --alignment index or --times");
                List<Double> grid = null;
                if (options.containsKey("times")) {
                    Path times = Path.of(options.get("times"));
                    grid = grid(times);
                    manifest.put("times_sha256", FollowupSupport.hash(times));
                }
                var groups = curves(input, metric, options.containsKey("coordinate"), midpoint, warnings, manifest);
                manifest.put("input_sha256", FollowupSupport.hash(input));
                manifest.put("metric", metric);
                manifest.put("groups", groups.size());
                try (var means = VariantScoreAnalysis.output(work, "summary.tsv", "group", "time_years", "replicates", "n_defined", "mean", "sem");
                     var cuts = rccr ? VariantScoreAnalysis.output(work, "crossings.tsv", "group", "replicate", "threshold",
                             "status", "candidates", "lower_years", "upper_years", "time_years") : null) {
                    for (var group : groups.entrySet()) {
                        summarize(group.getKey(), new ArrayList<>(group.getValue().values()), grid, byIndex, means, warnings);
                        if (rccr) crossings(group.getKey(), group.getValue(), linear, cuts, warnings);
                    }
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See msmc replicates --help.");
            return 2;
        }
    }

    private static String choice(String value, String name, String... allowed) throws IOException {
        if (!Arrays.asList(allowed).contains(value)) throw new IOException("Expected --" + name + " " + String.join("|", allowed));
        return value;
    }

    private static double number(String text, boolean allowMissing) throws IOException {
        if (allowMissing && text.equals("NA")) return NA;
        double n = Double.parseDouble(text);
        if (!Double.isFinite(n) || n < 0) throw new IOException("Expected a finite nonnegative value: " + text);
        return n == 0 ? 0 : n;
    }

    private static void add(List<Point> curve, double time, double value) throws IOException {
        if (!curve.isEmpty() && time <= curve.get(curve.size() - 1).time)
            throw new IOException("Replicate coordinates must be strictly increasing without duplicates, at " + time);
        curve.add(new Point(time, value));
    }

    private static Map<String,Map<String,List<Point>>> curves(Path input, String metric, boolean coordinateSpecified,
            boolean midpoint, List<String> warnings, Map<String,Object> manifest) throws IOException {
        var groups = new LinkedHashMap<String,Map<String,List<Point>>>();
        var hashes = new LinkedHashMap<String,String>();
        var files = new LinkedHashMap<String,Set<Path>>();
        try (var reader = FollowupSupport.textReader(input)) {
            String header = reader.readLine();
            boolean paths = "group\treplicate\ttrajectory".equals(header);
            if (!paths && !"group\treplicate\ttime_years\tvalue".equals(header))
                throw new IOException("Expected group, replicate and trajectory, or group, replicate, time_years and value TSV columns");
            if (!paths && coordinateSpecified) throw new IOException("Point input already supplies its coordinates; omit --coordinate");
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t", -1);
                if (f.length != (paths ? 3 : 4) || f[0].isBlank() || f[1].isBlank())
                    throw new IOException("Invalid grouped replicate row: " + line);
                var reps = groups.computeIfAbsent(f[0], k -> new LinkedHashMap<>());
                if (paths) {
                    if (f[2].isBlank() || reps.containsKey(f[1])) throw new IOException("Blank path or duplicate replicate ID in " + f[0]);
                    Path path = input.resolveSibling(f[2]).toRealPath();
                    if (!files.computeIfAbsent(f[0], k -> new HashSet<>()).add(path))
                        throw new IOException("Repeated trajectory file in group " + f[0] + ": " + path);
                    reps.put(f[1], trajectory(path, metric, midpoint, warnings));
                    hashes.put(path.toString(), FollowupSupport.hash(path));
                } else {
                    add(reps.computeIfAbsent(f[1], k -> new ArrayList<>()), number(f[2], false), number(f[3], true));
                }
            }
            manifest.put("coordinate_convention", paths ? (midpoint ? "interval midpoint in years" : "interval left boundary in years") : "supplied time_years");
        }
        if (groups.isEmpty()) throw new IOException("No replicate curves in " + input);
        if (!hashes.isEmpty()) manifest.put("trajectory_file_sha256", hashes);
        return groups;
    }

    private static List<Point> trajectory(Path path, String metric, boolean midpoint, List<String> warnings) throws IOException {
        var curve = new ArrayList<Point>();
        try (var in = FollowupSupport.textReader(path)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty trajectory file " + path);
            List<String> columns = Arrays.asList(header.split("\t", -1));
            int idx = columns.indexOf("time_index"), a = columns.indexOf("left_years"), b = columns.indexOf("right_years");
            int y = columns.indexOf(metric);
            if (new HashSet<>(columns).size() != columns.size() || Math.min(Math.min(idx, y), Math.min(a, b)) < 0)
                throw new IOException("Expected distinct trajectory columns time_index, left_years, right_years and " + metric + " in " + path);
            int expected = 0;
            double previousRight = NA;
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t", -1);
                if (f.length != columns.size() || Integer.parseInt(f[idx]) != expected++)
                    throw new IOException("Invalid trajectory row or interval index in " + path);
                double left = number(f[a], false);
                double right = f[b].equals("inf") ? Double.POSITIVE_INFINITY : number(f[b], false);
                double value = number(f[y], true);
                if (right <= left || (!Double.isNaN(previousRight) && previousRight != left))
                    throw new IOException("Disjoint or unordered trajectory intervals in " + path);
                previousRight = right;
                if (midpoint && !Double.isFinite(right)) {
                    warnings.add("Omitted the open terminal interval in " + path + " because its midpoint is undefined. Supply a finite study interval or use left-boundary coordinates when appropriate.");
                } else add(curve, midpoint ? left + (right - left) / 2 : left, value);
            }
        }
        if (curve.isEmpty()) throw new IOException("No finite trajectory coordinates for " + metric + " in " + path);
        return curve;
    }

    private static List<Double> grid(Path path) throws IOException {
        var times = new ArrayList<Double>();
        try (var reader = FollowupSupport.textReader(path)) {
            if (!"time_years".equals(reader.readLine())) throw new IOException("Expected time_years header in --times");
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                double t = number(line, false);
                if (!times.isEmpty() && t <= times.get(times.size()-1)) throw new IOException("--times must be strictly increasing");
                times.add(t);
            }
        }
        if (times.isEmpty()) throw new IOException("Empty --times grid");
        return times;
    }

    private static double interpolate(List<Point> points, double x) {
        int low = 0, high = points.size();
        while (low < high) {
            int m = low + (high - low) / 2;
            if (points.get(m).time < x) low = m + 1;
            else high = m;
        }
        if (low < points.size() && points.get(low).time == x) return points.get(low).value;
        if (low == 0 || low == points.size()) return NA;
        Point a = points.get(low - 1), b = points.get(low);
        return a.value + (x - a.time) / (b.time - a.time) * (b.value - a.value);
    }

    private static void summarize(String name, List<List<Point>> reps, List<Double> grid, boolean byIndex,
                                  VariantScoreAnalysis.TableWriter out, List<String> warnings) throws IOException {
        int rows = grid == null ? reps.get(0).size() : grid.size();
        if (grid == null && reps.stream().anyMatch(r -> r.size() != rows))
            throw new IOException("Different numbers of intervals in " + name + ". Supply a common --times grid for interpolation");
        int incomplete = 0, noSem = 0;
        double[] values = new double[reps.size()];
        for (int i = 0; i < rows; i++) {
            double firstTime = grid == null ? reps.get(0).get(i).time : grid.get(i);
            double xMean = 0, mean = 0;
            int n = 0;
            for (int j = 0; j < reps.size(); j++) {
                List<Point> r = reps.get(j);
                double x = grid == null ? r.get(i).time : firstTime;
                if (grid == null && !byIndex && x != firstTime)
                    throw new IOException("Replicate times differ in " + name + ". Choose --alignment index or supply an explicit --times grid");
                xMean += (x - xMean) / (j + 1);
                double value = grid == null ? r.get(i).value : interpolate(r, x);
                if (Double.isFinite(value)) {
                    values[n++] = value;
                    mean += (value - mean) / n;
                }
            }
            if (n < reps.size()) incomplete++;
            if (n < 2) noSem++;
            out.printRecord(name, xMean, reps.size(), n, text(n > 0 ? mean : NA), text(sem(values, n)));
        }
        if (incomplete > 0) warnings.add(name + " has missing or out-of-range values at " + incomplete
                + " summary points. Check n_defined for the available replicate count; values outside the fitted range are NA.");
        if (noSem > 0) warnings.add(name + " has fewer than two defined replicates at " + noSem
                + " points. SEM is NA; additional replicate estimates are needed.");
    }

    private static double sem(double[] values, int n) {
        if (n < 2) return NA;
        double min = values[0], max = values[0];
        for (int i = 1; i < n; i++) {
            min = Math.min(min, values[i]);
            max = Math.max(max, values[i]);
        }
        double scale = max - min;
        if (scale == 0) return 0;
        double center = 0;
        for (int i = 0; i < n; i++) center += ((values[i] - min) / scale - center) / (i + 1);
        double squares = 0;
        for (int i = 0; i < n; i++) {
            double scaled = (values[i] - min) / scale - center;
            squares += scaled * scaled;
        }
        return scale * Math.sqrt(squares / (n - 1) / n);
    }

    private static void crossings(String group, Map<String,List<Point>> replicates, boolean linear,
                                  VariantScoreAnalysis.TableWriter out, List<String> warnings) throws IOException {
        var counts = new LinkedHashMap<String,Integer>();
        for (var rep : replicates.entrySet()) {
            for (double threshold : new double[]{0.5, 0.9}) {
                var c = crossing(rep.getValue(), threshold, linear);
                out.printRecord(group, rep.getKey(), threshold, c.status, c.candidates, text(c.lower), text(c.upper), text(c.time));
                if (!Double.isFinite(c.time) && !c.status.equals("bracketed")) counts.merge(c.status, 1, Integer::sum);
            }
        }
        if (!counts.isEmpty()) warnings.add("Unresolved threshold ages for " + group + ": " + counts
                + ". Inspect each replicate in crossings.tsv and its original time range.");
    }

    private static Crossing crossing(List<Point> points, double threshold, boolean linear) {
        var hits = new ArrayList<Hit>();
        boolean missing = false;
        for (int i = 0; i < points.size(); i++) {
            Point a = points.get(i);
            if (Double.isNaN(a.value)) { missing = true; continue; }
            if (a.value == threshold) {
                int j = i;
                while (j + 1 < points.size() && points.get(j + 1).value == threshold) j++;
                hits.add(new Hit(a.time, points.get(j).time, j == i ? a.time : NA, j == i ? "exact" : "plateau"));
                i = j;
            } else if (i + 1 < points.size()) {
                Point b = points.get(i + 1);
                if ((a.value < threshold && b.value > threshold) || (a.value > threshold && b.value < threshold)) {
                    double fraction = (threshold - a.value) / (b.value - a.value);
                    hits.add(new Hit(a.time, b.time, linear ? a.time + fraction * (b.time - a.time) : NA,
                            linear ? "interpolated" : "bracketed"));
                }
            }
        }
        if (missing) return new Crossing("incomplete", hits.size(), NA, NA, NA);
        if (hits.size() > 1) return new Crossing("multiple", hits.size(), NA, NA, NA);
        if (hits.size() == 1) {
            Hit h = hits.get(0);
            return new Crossing(h.status, 1, h.lower, h.upper, h.time);
        }
        boolean above = points.get(0).value > threshold;
        return new Crossing(above ? "left_censored" : "right_censored", 0,
                above ? NA : points.get(points.size() - 1).time, above ? points.get(0).time : NA, NA);
    }

    private static String text(double value) { return Double.isNaN(value) ? "NA" : Double.toString(value); }
}
