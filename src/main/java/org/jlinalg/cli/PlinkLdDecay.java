/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.CancellationException;

import org.jlinalg.genetics.HardcallLd;
import org.jlinalg.genetics.HardcallLd.Calls;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Mean PLINK hard-call r² by physical distance, one pass per independent founder panel. */
final class PlinkLdDecay implements PlinkLdInputs.RowSink {
    private static final Set<String> FLAGS = Set.of("task", "bfile", "extract", "keep", "decay-panels",
            "format", "stat", "bin-bp", "bin-rule", "zero-distance", "ld-window", "ld-window-kb",
            "out", "options-file");
    record Panel(String label, Map<String,String> input) {}
    private record Row(int bp, Calls calls) {}
    private record Bins(int max, int width, int count, int rank, boolean left, boolean includeZero) {
        static Bins read(Map<String,String> options) throws IOException {
            if (!options.getOrDefault("stat", "r2").equals("r2"))
                throw new IOException("Use --stat r2 for decay. For signed correlations choose table or square");
            if (!options.containsKey("ld-window-kb") || !options.containsKey("bin-bp"))
                throw new IOException("Specify --ld-window-kb and --bin-bp for the intended distance scale");
            int max;
            try {
                max = PlinkLdCli.decimal(options, "ld-window-kb", "").movePointRight(3).intValueExact();
            } catch (ArithmeticException ex) {
                throw new IOException("Use --ld-window-kb corresponding to a whole number of bp up to 2147483647", ex);
            }
            if (max < 1) throw new IOException("Require a positive --ld-window-kb for decay");
            int width = positive(options.get("bin-bp"), "--bin-bp");
            int count = (max - 1) / width + 1;
            int rank = FollowupSupport.integer(options, "ld-window", Integer.MAX_VALUE, 2, Integer.MAX_VALUE);
            String edge = options.getOrDefault("bin-rule", "right");
            String zero = options.getOrDefault("zero-distance", "exclude");
            if (!Set.of("left","right").contains(edge) || !Set.of("include","exclude").contains(zero))
                throw new IOException("Choose --bin-rule right|left and --zero-distance exclude|include");
            if (width == 1 && count > 1 && edge.equals("left") && zero.equals("exclude"))
                throw new IOException("Use --bin-rule right for one-bp bins starting at 1 bp");
            if (count * 144L > Runtime.getRuntime().maxMemory() / 6)
                throw new IOException("Too many LD bins for this heap. Increase --bin-bp or reduce --ld-window-kb");
            return new Bins(max, width, count, rank, edge.equals("left"), zero.equals("include"));
        }

        int index(int distance) {
            return left ? Math.min(distance / width, count - 1) : Math.max(0, distance - 1) / width;
        }

        int start(int index) {
            if (index == 0) return includeZero ? 0 : 1;
            return index * width + (left ? 0 : 1);
        }

        int end(int index) {
            return index == count - 1 ? max : (index + 1) * width - (left ? 1 : 0);
        }
    }

    private static final class Bin {
        long defined, insufficient, constant, zero;
        int minN = Integer.MAX_VALUE, maxN;
        double sum, correction;
        void add(HardcallLd.Pair pair) {
            switch (pair.status()) {
                case INSUFFICIENT_PAIRED_CALLS -> insufficient++;
                case CONSTANT_FIRST, CONSTANT_SECOND, CONSTANT_BOTH -> constant++;
                case DEFINED -> {
                    defined++;
                    if (pair.rSquared() == 0) zero++;
                    minN = Math.min(minN, pair.pairedCalls());
                    maxN = Math.max(maxN, pair.pairedCalls());
                    // Compensated sum of unrounded r² values, one vote per defined pair.
                    double delta = pair.rSquared() - correction;
                    double next = sum + delta;
                    correction = (next - sum) - delta;
                    sum = next;
                }
            }
        }
        long undefined() { return insufficient + constant; }
    }

    private final Bins bins;
    private final Bin[] totals;
    private final ArrayDeque<Row> window = new ArrayDeque<>();
    private long colocated;
    private int chromosome, peak;

    private PlinkLdDecay(Bins bins) {
        this.bins = bins;
        totals = new Bin[bins.count];
        for (int i = 0; i < totals.length; i++) totals[i] = new Bin();
    }

    private static void checkInterrupt() {
        if (Thread.currentThread().isInterrupted()) throw new CancellationException("LD decay interrupted");
    }

    @Override public void accept(PlinkLdInputs.Marker marker, Calls calls) throws IOException {
        if (marker.chr() != chromosome) {
            window.clear();
            chromosome = marker.chr();
        }
        // Sorted BIM positions and ranks allow removal from the oldest end.
        while (!window.isEmpty() && (window.size() >= bins.rank || marker.bp() - window.getFirst().bp > bins.max))
            window.removeFirst();
        long bytesPerRow = 320 + 24L * ((calls.frame().selectedSamples() + 63L) / 64);
        if ((window.size() + 1L) * bytesPerRow > Runtime.getRuntime().maxMemory() / 4)
            throw new IOException("LD window exceeds a quarter of the heap. Increase -Xmx or select fewer markers");
        for (Row previous : window) {
            int distance = marker.bp() - previous.bp;
            if (distance == 0) {
                colocated++;
                if (!bins.includeZero) continue;
            }
            totals[bins.index(distance)].add(HardcallLd.pair(previous.calls, calls, PlinkLdDecay::checkInterrupt));
        }
        window.addLast(new Row(marker.bp(), calls));
        peak = Math.max(peak, window.size());
    }

    static List<Panel> panels(Map<String,String> opts, Map<String,Object> manifest, String option) throws IOException {
        if (!opts.containsKey(option)) {
            if (!opts.containsKey("bfile")) throw new IOException("Supply --bfile or --" + option);
            return List.of(new Panel("all", opts));
        }
        for (String key : List.of("bfile", "keep", "extract"))
            if (opts.containsKey(key)) throw new IOException("Use the --" + option + " columns instead of --" + key);
        var pin = input(opts, option);
        manifest.put(option.replace('-', '_') + "_sha256", pin.sha256());
        var list = new ArrayList<Panel>();
        var seen = new HashSet<String>();
        String[] header = {"panel", "bfile", "keep", "extract"};
        try (var file = open(pin.path(), header)) {
            if (!file.getHeaderNames().equals(List.of(header)))
                throw new IOException("Expected tab-separated panel, bfile, keep and extract in order");
            for (var row : file) {
                String label = field(row, "panel");
                if (!label.matches("[A-Za-z0-9][A-Za-z0-9._-]{0,63}") || !seen.add(label))
                    throw new IOException("Use unique panel names of 1 to 64 letters, digits, dots, underscores or hyphens, starting with a letter or digit");
                var selection = new LinkedHashMap<String,String>();
                for (String key : List.of("bfile", "keep", "extract")) {
                    String value = field(row, key);
                    if (!key.equals("bfile") && value.equals("NA")) continue;
                    selection.put(key, pin.path().resolveSibling(value).normalize().toString());
                }
                list.add(new Panel(label, selection));
            }
        }
        pin.check();
        if (list.isEmpty()) throw new IOException("Supply at least one row in --" + option);
        return list;
    }

    static void run(Path dir, Map<String,String> opts, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        PlinkToolsCli.validateOptions(opts, FLAGS);
        Bins bins = Bins.read(opts);
        List<Panel> panels = panels(opts, manifest, "decay-panels");
        manifest.put("format", "decay");
        manifest.put("statistic", "mean of defined pairwise-complete r2");
        manifest.put("bin_width_bp", bins.width);
        manifest.put("bin_rule", bins.left ? "left" : "right");
        manifest.put("zero_distance_included", bins.includeZero);
        manifest.put("bp_gap_inclusive", bins.max);
        manifest.put("rank_gap_exclusive", opts.containsKey("ld-window") ? bins.rank : "unlimited");
        var sources = new LinkedHashMap<String,Object>();
        manifest.put("panels", sources);
        var curves = new LinkedHashMap<String,double[]>();
        boolean draw = panels.size() <= 24 && (long) panels.size() * bins.count <= 5000;
        try (var table = output(dir, "decay.tsv", "PANEL", "BIN", "START_BP", "END_BP", "PAIRS",
                    "DEFINED", "UNDEFINED", "MEAN_R2", "ZERO_R2", "INSUFFICIENT", "CONSTANT",
                    "MIN_N", "MAX_N", "SUM_R2");
             var summary = output(dir, "panels.tsv", "PANEL", "FOUNDERS", "MARKERS", "PAIRS", "DEFINED",
                    "UNDEFINED", "COLOCATED", "EMPTY_BINS", "UNDEFINED_ONLY_BINS", "PEAK_WINDOW")) {
            for (Panel panel : panels) {
                var meta = new LinkedHashMap<String,Object>();
                var notes = new ArrayList<String>();
                var decay = new PlinkLdDecay(bins);
                try {
                    PlinkLdInputs.stream(panel.input, meta, notes, decay);
                } catch (VariantScoreAnalysis.Unavailable e) {
                    throw new VariantScoreAnalysis.Unavailable("Panel " + panel.label + ". " + e.getMessage());
                } catch (IOException e) {
                    throw new IOException("Panel " + panel.label + ". " + e.getMessage(), e);
                }
                sources.put(panel.label, meta);
                for (String note : notes) warnings.add("Panel " + panel.label + ". " + note);
                double[] values = draw ? new double[bins.count] : null;
                long defined = 0, undefined = 0;
                int empty = 0, noEstimate = 0;
                for (int i = 0; i < bins.count; i++) {
                    Bin b = decay.totals[i];
                    defined += b.defined;
                    undefined += b.undefined();
                    long pairs = b.defined + b.undefined();
                    if (pairs == 0) empty++;
                    else if (b.defined == 0) noEstimate++;
                    double mean = b.defined == 0 ? Double.NaN : b.sum / b.defined;
                    if (draw) values[i] = mean;
                    table.printRecord(panel.label, i + 1, bins.start(i), bins.end(i), pairs, b.defined,
                            b.undefined(), b.defined == 0 ? "NA" : mean, b.zero, b.insufficient, b.constant,
                            b.defined == 0 ? "NA" : b.minN, b.defined == 0 ? "NA" : b.maxN, b.sum);
                }
                if (draw) curves.put(panel.label, values);
                summary.printRecord(panel.label, meta.get("founders"), meta.get("selected_markers"),
                        defined + undefined, defined, undefined, decay.colocated, empty, noEstimate, decay.peak);
                if (decay.colocated > 0 && !bins.includeZero)
                    warnings.add("WARNING. Panel " + panel.label + " excluded " + decay.colocated
                            + " same-position pairs. Review coordinates or specify --zero-distance include.");
                if (undefined > 0)
                    warnings.add("WARNING. Panel " + panel.label + " omitted " + undefined
                            + " undefined correlations from means. Inspect INSUFFICIENT and CONSTANT in decay.tsv.");
                if (defined == 0)
                    warnings.add("WARNING. Panel " + panel.label
                            + " has no defined LD estimates. Check marker spacing, the window and founder calls.");
            }
        }
        if (draw) PlinkLdDecayPlot.write(dir, bins.max, bins.width, curves);
        else warnings.add("WARNING. Plot skipped for more than 24 panels or 5,000 total bins. "
                + "Use decay.tsv or plot a smaller selection.");
    }
}
