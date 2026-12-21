/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native GC-FID measurements and reviewed fatty-acid profiles. */
final class ChemStationCli {
    private ChemStationCli() {}

    private static final String HELP = """
            chemstation trace --signal FID1A.ch --out NEW
            chemstation report --report Result.xml|Report.TXT --sample ID [--signal FID1A.ch] --out NEW
            chemstation integrate --signal FID1A.ch --windows FILE --sample ID --out NEW
            chemstation profile --areas FILE --assignments FILE [--ratios FILE] --out NEW
            Read GC-FID pA channels in encodings 179 and 181. Use FID1 A area reports.
            XML supports a linear baseline check against a paired signal.
            Windows TSV columns are PEAK START_MIN END_MIN BASE_START_PA BASE_END_PA.
            Use a dot for both baselines to join interpolated endpoint levels.
            Areas TSV columns are SAMPLE PEAK AREA. Assign every peak using SAMPLE PEAK TRAIT
            CLASS MULTIPLIER. Include all fatty acids in the total. EXCLUDE removes a standard.
            Use TRAIT NUMERATOR DENOMINATOR for ratios. See docs/literature/chemstation.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var allowed = switch (op) {
                case "trace" -> Set.of("out","signal");
                case "report" -> Set.of("out","report","signal","sample");
                case "integrate" -> Set.of("out","windows","signal","sample");
                case "profile" -> Set.of("out","areas","assignments","ratios");
                default -> throw new IllegalArgumentException("Choose trace, report, integrate or profile");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return execute("chemstation", op, opts, out, err, (dir, manifest, warnings) -> {
                if (op.equals("profile")) ChemProfile.run(opts, dir, manifest, warnings);
                else analyze(op, opts, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See chemstation --help.");
            return 2;
        }
    }

    private static String id(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Use a nonblank identifier without padding or control characters");
        return s;
    }

    private static void analyze(String op, Map<String,String> opts, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        ChemSignal signal = null;
        if (!op.equals("report") || opts.containsKey("signal")) {
            Pin raw = input(opts, "signal");
            signal = ChemSignal.read(raw.path());
            raw.check();
            manifest.put("signal_sha256", raw.sha256());
            manifest.put("encoding", signal.version());
            manifest.put("points", signal.minutes().length);
            try (var trace = output(dir, "trace.tsv", "MINUTES", "PA")) {
                for (int i = 0; i < signal.minutes().length; i++)
                    trace.printRecord(signal.minutes()[i], signal.values()[i]);
            }
            if (op.equals("trace")) return;
        }
        String sample = id(FollowupSupport.required(opts, "sample"));
        boolean manual = op.equals("integrate");
        String name = manual ? "windows" : "report";
        Pin source = input(opts, name);
        manifest.put(name + "_sha256", source.sha256());
        try (var out = output(dir, "peaks.tsv", "SAMPLE","PEAK","AREA","RT_MIN","HEIGHT_PA","AREA_PERCENT",
                "AREA_SUM","WIDTH_MIN","START_MIN","END_MIN","BASE_START_PA","BASE_END_PA",
                "OVERLAP","CHECK_AREA","CHECK_RELATIVE_ERROR")) {
            if (manual) integrate(source, signal, sample, out, warnings);
            else report(ChemReport.read(source.path()), signal, sample, out, manifest, warnings);
        }
        source.check();
    }

    private record Interval(String key, double start, double end, double left, double right) {}
    record Measurement(double area, double time, double height) {}

    private static int insertion(double[] x, double t) {
        int i = Arrays.binarySearch(x, t);
        return i < 0 ? -i-1 : i;
    }

    private static double level(ChemSignal signal, double t) throws IOException {
        double[] x = signal.minutes(), y = signal.values();
        if (t < x[0] || t > x[x.length-1] || !Double.isFinite(t))
            throw new IOException("Boundary " + t + " falls outside trace. Check units and injection");
        int i = insertion(x, t);
        if (x[i] == t) return y[i];
        return y[i-1] + (y[i]-y[i-1])*((t-x[i-1])/(x[i]-x[i-1]));
    }

    /** Piecewise linear signal minus a straight baseline. Keep signed contributions.
     * Integrate in seconds and report the sampled apex in minutes. */
    static Measurement measure(ChemSignal signal, double start, double end,
                               double left, double right) throws IOException {
        if (!(end > start) || !Double.isFinite(left) || !Double.isFinite(right))
            throw new IOException("Check interval order and both baseline levels");
        double[] x = signal.minutes(), y = signal.values();
        double previous = start, height = level(signal, start) - left;
        double lastHeight = level(signal, end) - right;
        double best = height, when = start, area = 0;
        int i = insertion(x, start);
        if (x[i] == start) i++;
        int stop = insertion(x, end);
        if (i >= stop) throw new IOException("Interval has no interior measurement. Review the peak boundaries");
        for (; i < stop; i++) {
            double value = y[i] - (left + (right-left)*((x[i]-start)/(end-start)));
            area += (x[i]-previous)*(height+value)*30;
            if (value > best) {
                best = value;
                when = x[i];
            }
            previous = x[i];
            height = value;
        }
        area += (end-previous)*(height+lastHeight)*30;
        if (!Double.isFinite(area)) throw new IOException("Nonfinite integral. Check signal and baselines");
        return lastHeight > best ? new Measurement(area, end, lastHeight) : new Measurement(area, when, best);
    }

    private static void integrate(Pin source, ChemSignal signal, String sample, TableWriter out,
                                  List<String> warnings) throws IOException {
        var windows = new ArrayList<Interval>();
        var names = new HashSet<String>();
        try (var file = open(source.path(), "PEAK","START_MIN","END_MIN","BASE_START_PA","BASE_END_PA")) {
            for (var row : file) {
                String key = id(field(row, "PEAK"));
                if (!names.add(key)) throw new IOException("Duplicate peak " + key);
                double start = number(field(row, "START_MIN"), "START_MIN");
                double end = number(field(row, "END_MIN"), "END_MIN");
                String left = field(row, "BASE_START_PA"), right = field(row, "BASE_END_PA");
                if (left.equals(".") != right.equals("."))
                    throw new IOException("Specify both baseline levels or use two dots for " + key);
                windows.add(new Interval(key, start, end,
                        left.equals(".") ? level(signal, start) : number(left, "BASE_START_PA"),
                        right.equals(".") ? level(signal, end) : number(right, "BASE_END_PA")));
            }
        }
        if (windows.isEmpty()) throw new Unavailable("Supply reviewed peak intervals");
        windows.sort(Comparator.comparingDouble(Interval::start));
        var values = new ArrayList<Measurement>();
        double last = Double.NEGATIVE_INFINITY, total = 0;
        for (Interval p : windows) {
            if (p.start < last)
                throw new IOException("Overlapping window " + p.key + ". Review the split or use original integration results");
            Measurement m = measure(signal, p.start, p.end, p.left, p.right);
            if (!(m.area > 0)) throw new IOException("Nonpositive integral for " + p.key + ". Review the baseline");
            values.add(m);
            last = p.end;
            total += m.area;
        }
        if (!Double.isFinite(total)) throw new IOException("Overflow in peak area sum");
        for (int i = 0; i < windows.size(); i++) {
            Interval p = windows.get(i);
            Measurement m = values.get(i);
            out.printRecord(sample, p.key, m.area, m.time, m.height, m.area/total*100, total, "NA",
                    p.start, p.end, p.left, p.right, "FALSE", "NA", "NA");
        }
        warnings.add("WARNING. Area percentages use only the supplied windows. Check baseline placement, "
                + "standards, assignments and response factors before interpreting composition.");
    }

    // Two touching retention intervals do not share any area.
    private static boolean[] overlaps(List<ChemReport.Peak> peaks) {
        boolean[] flags = new boolean[peaks.size()];
        var order = new ArrayList<Integer>();
        for (int i = 0; i < peaks.size(); i++) order.add(i);
        order.sort(Comparator.comparingDouble(i -> peaks.get(i).start()));
        int longest = -1;
        for (int i : order) {
            if (longest >= 0 && peaks.get(i).start() < peaks.get(longest).end())
                flags[i] = flags[longest] = true;
            if (longest < 0 || peaks.get(i).end() > peaks.get(longest).end()) longest = i;
        }
        return flags;
    }

    private static Object value(double x) {
        return Double.isNaN(x) ? "NA" : x;
    }

    private static void report(ChemReport r, ChemSignal signal, String sample, TableWriter out,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        boolean xml = r.format().equals("XML");
        if (signal != null && xml) {
            double[] x = signal.minutes();
            if (Math.abs(x[0]-r.start()) > 5.01e-7 || Math.abs(x[x.length-1]-r.end()) > 5.01e-7)
                throw new IOException("Acquisition times differ. Pair FID1A.ch and Result.xml from the same injection");
        }
        if (!xml) warnings.add("WARNING. Text reports lack integration boundaries. Verify injection identity "
                + "and use Result.xml with a matching trace for a baseline comparison.");
        var peaks = r.peaks();
        boolean[] shared = overlaps(peaks);
        int overlap = 0, different = 0, zeros = 0;
        double sum = 0, percent = 0;
        for (int i = 0; i < peaks.size(); i++) {
            var p = peaks.get(i);
            if (signal != null && (p.rt() < signal.minutes()[0] || p.rt() > signal.minutes()[signal.minutes().length-1]))
                throw new IOException("Retention time outside the supplied trace. Check injection identity");
            sum += p.area();
            percent += p.percent();
            if (shared[i]) overlap++;
            if (p.area() == 0) zeros++;
            double area = Double.NaN, delta = Double.NaN;
            if (signal != null && xml) {
                area = measure(signal, p.start(), p.end(), p.baseStart(), p.baseEnd()).area;
                if (p.area() > 0) {
                    delta = (area-p.area())/p.area();
                    if (!Double.isFinite(delta)) throw new IOException("Cannot compare peak area at " + p.rt());
                    if (!shared[i] && Math.abs(delta) > 1e-4) different++;
                }
            }
            out.printRecord(sample, i+1, p.area(), p.rt(), p.height(), p.percent(), r.areaSum(), p.width(),
                    value(p.start()), value(p.end()), value(p.baseStart()), value(p.baseEnd()),
                    xml ? (shared[i] ? "TRUE" : "FALSE") : "NA", value(area), value(delta));
        }
        if (!Double.isFinite(sum) || !Double.isFinite(percent)) throw new IOException("Nonfinite report totals");
        manifest.put("report_format", r.format());
        manifest.put("reported_area_sum", r.areaSum());
        manifest.put("sum_of_peak_areas", sum);
        manifest.put("sum_of_percentages", percent);
        manifest.put("linear_check", signal != null && xml);
        if (Math.abs(sum/r.areaSum()-1) > 1e-5 || Math.abs(percent-100) > 0.001)
            warnings.add("WARNING. Listed peaks sum to " + sum + " and " + percent + "%. The report uses "
                    + r.areaSum() + " as denominator. Inspect exclusions and standards before using percentages.");
        if (zeros > 0) warnings.add("WARNING. " + zeros + " original peak areas are zero. Relative errors "
                + "are unavailable. Review detection limits before profiling.");
        if (overlap > 0) warnings.add("WARNING. " + overlap + " peaks overlap. Check vendor splits and skimming. "
                + "Use reported areas for these peaks. A straight baseline cannot resolve overlapping signals.");
        if (different > 0) warnings.add("WARNING. " + different + " isolated areas differ by more than 0.01%. "
                + "Check the paired signal and baseline settings. Original areas are preserved.");
    }
}
