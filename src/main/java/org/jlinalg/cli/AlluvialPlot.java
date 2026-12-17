/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/** Positive, complete alluvia in wide format, with ggalluvial's default stacking. */
final class AlluvialPlot {
    private AlluvialPlot() {}

    private static final String[] TABLEAU = {"#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
            "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC"};

    private record Band(int deposit, double min, double max) {
        double mid() { return min + (max - min) / 2; }
    }
    private record Flow(String id, int row, BigDecimal weight, String[] label, int[] rank, Band[] bands) {
        String fill() { return TABLEAU[rank[0] % TABLEAU.length]; }
    }
    private record Stratum(String label, double weight, Band band, String color) {}
    private record Axis(String name, List<Stratum> strata) {}

    static void run(Path file, Path dir, Map<String,String> opts, Map<String,Object> meta,
                    List<String> warnings) throws Exception {
        List<String> stages = Arrays.stream(opts.getOrDefault("stages", "").split(",", -1))
                .map(String::strip).toList();
        if (stages.size() < 2 || new HashSet<>(stages).size() != stages.size()
                || stages.contains("weight") || stages.contains("id"))
            throw new IOException("Specify at least two distinct category columns with --stages A,B,...");
        for (String name : stages) checkText(name);
        String order = opts.getOrDefault("order", "alphabetical");
        if (!order.equals("alphabetical") && !order.equals("input"))
            throw new IOException("Choose alphabetical or input for --order");
        var paths = read(file, stages);
        var axes = stack(paths, stages, order.equals("input"), warnings);
        var first = axes.get(0).strata();
        double total = first.get(first.size() - 1).band().max();
        if (first.size() > TABLEAU.length)
            warnings.add("Tableau 10 colors repeat across " + first.size()
                    + " first-stage categories. Use id and stratum in lodes.tsv to distinguish paths.");

        try (var strata = VariantScoreAnalysis.output(dir, "strata.tsv", "x", "stage", "stratum", "deposit",
                     "weight", "ymin", "y", "ymax", "prop");
             var lodes = VariantScoreAnalysis.output(dir, "lodes.tsv", "id", "alluvium", "x", "stage", "stratum",
                     "deposit", "weight", "ymin", "y", "ymax", "prop", "fill")) {
            for (int j = 0; j < axes.size(); j++) {
                Axis axis = axes.get(j);
                for (Stratum s : axis.strata()) {
                    Band b = s.band();
                    strata.printRecord(j + 1, axis.name(), s.label(), b.deposit(), s.weight(),
                            b.min(), b.mid(), b.max(), s.weight() / total);
                }
                for (Flow path : paths) {
                    Band b = path.bands()[j];
                    double w = path.weight().doubleValue();
                    lodes.printRecord(path.id(), path.row(), j + 1, axis.name(), path.label()[j], b.deposit(),
                            w, b.min(), b.mid(), b.max(), w / total, path.fill());
                }
            }
        }
        meta.put("stages", stages);
        meta.put("order", order);
        meta.put("paths", paths.size());
        meta.put("total_weight", total);
        meta.put("lode_guidance", "zigzag");
        meta.put("palette", "Tableau 10");
        meta.put("fill_stage", stages.get(0));
        try (var svg = Files.newBufferedWriter(dir.resolve("plot.svg"))) {
            int maxRows = axes.stream().mapToInt(a -> a.strata().size()).max().orElseThrow();
            double height = Math.max(360, maxRows * 30.0);
            if (paths.stream().anyMatch(p -> p.weight().doubleValue() / total * height < 1))
                warnings.add("Some paths are thinner than one pixel at natural size. Zoom the vector plot "
                        + "or use the exact weights in lodes.tsv.");
            new Figure(svg, total, height).draw(axes, paths);
        }
    }

    private static List<Flow> read(Path file, List<String> stages) throws IOException {
        var paths = new ArrayList<Flow>();
        var ids = new HashSet<String>();
        int n = stages.size();
        try (var data = AnalysisFileSupport.open(file, "id", "weight")) {
            if (!data.getHeaderNames().containsAll(stages))
                throw new IOException("Check --stages against the input column names");
            for (var row : data) {
                String id = AnalysisFileSupport.field(row, "id");
                if (!ids.add(id)) throw new IOException("Duplicate id at row " + row.getRecordNumber());
                double w = AnalysisFileSupport.number(AnalysisFileSupport.field(row, "weight"), "weight");
                if (w <= 0) throw new IOException("Supply a positive weight at row " + row.getRecordNumber());
                String[] labels = new String[n];
                for (int j = 0; j < n; j++) {
                    labels[j] = AnalysisFileSupport.field(row, stages.get(j));
                    checkText(labels[j]);
                }
                paths.add(new Flow(id, paths.size() + 1, BigDecimal.valueOf(w), labels, new int[n], new Band[n]));
            }
        }
        if (paths.isEmpty()) throw new IOException("Supply at least one path after the header");
        return paths;
    }

    private static void checkText(String text) throws IOException {
        if (text.isBlank() || text.codePoints().anyMatch(c -> Character.isISOControl(c) || c == 0xfffe || c == 0xffff))
            throw new IOException("Use nonblank stage and category names without control characters");
    }

    private static List<Axis> stack(List<Flow> paths, List<String> stages, boolean inputOrder,
                                    List<String> warnings) throws IOException {
        // to_lodes_form(discern=FALSE) pools factor levels in axis order before
        // calculating deposits. A repeated label therefore keeps its earlier rank.
        var levels = new LinkedHashMap<String,Integer>();
        boolean shared = false;
        for (int j = 0; j < stages.size(); j++) {
            var local = new LinkedHashSet<String>();
            for (Flow path : paths) local.add(path.label()[j]);
            var labels = new ArrayList<>(local);
            if (!inputOrder) labels.sort(null);
            for (String label : labels)
                if (levels.putIfAbsent(label, levels.size()) != null) shared = true;
            for (Flow path : paths) path.rank()[j] = levels.get(path.label()[j]);
        }

        if (shared) warnings.add("Some category labels appear at multiple stages and share their first level order. "
                + "Use stage-specific labels if they represent distinct categories.");
        var axes = new ArrayList<Axis>();
        var sorted = new ArrayList<>(paths);
        int deposit = 0;
        for (int j = 0; j < stages.size(); j++) {
            int[] priority = zigzag(stages.size(), j);
            // Positive values and reverse=TRUE stack higher factor codes at
            // the bottom. Equal complete paths use reverse alluvium number.
            sorted.sort((a, b) -> {
                for (int axis : priority) {
                    int c = Integer.compare(b.rank()[axis], a.rank()[axis]);
                    if (c != 0) return c;
                }
                return Integer.compare(b.row(), a.row());
            });
            var strata = new ArrayList<Stratum>();
            BigDecimal cursor = BigDecimal.ZERO;
            int next = 0;
            while (next < sorted.size()) {
                Flow first = sorted.get(next);
                String label = first.label()[j];
                BigDecimal start = cursor;
                deposit++;
                do {
                    Flow path = sorted.get(next++);
                    double lo = cursor.doubleValue();
                    // Exact decimal sums prevent axis-dependent drift at shared boundaries.
                    cursor = cursor.add(path.weight());
                    double hi = cursor.doubleValue();
                    if (!Double.isFinite(hi) || hi <= lo)
                        throw new IOException("Path weights exceed the numeric range for distinct stacked bounds. "
                                + "Rescale weights or aggregate very small paths before plotting.");
                    path.bands()[j] = new Band(deposit, lo, hi);
                } while (next < sorted.size() && sorted.get(next).label()[j].equals(label));
                strata.add(new Stratum(label, cursor.subtract(start).doubleValue(),
                        new Band(deposit, start.doubleValue(), cursor.doubleValue()),
                        j == 0 ? first.fill() : "#40566B"));
            }
            axes.add(new Axis(stages.get(j), strata));
        }
        return axes;
    }

    /** Prioritize the nearer end at each distance, moving right first at the middle axis. */
    private static int[] zigzag(int n, int axis) {
        int[] priority = new int[n];
        priority[0] = axis;
        int outward = axis < n / 2 ? -1 : 1;
        int next = 1;
        for (int d = 1; next < n; d++) {
            int first = axis + outward * d, second = axis - outward * d;
            if (first >= 0 && first < n) priority[next++] = first;
            if (second >= 0 && second < n) priority[next++] = second;
        }
        return priority;
    }

    /** Draw ribbons at their exact lode boundaries, moving only labels to prevent collisions. */
    private record Figure(BufferedWriter svg, double total, double height) {
        private static final String INK = "#172C46", MUTED = "#51657B", GUIDE = "#8197AA";
        private static final int TOP = 112, MARGIN = 26, NODE = 10;

        void draw(List<Axis> axes, List<Flow> paths) throws IOException {
            int n = axes.size();
            double[] left = new double[n], right = new double[n];
            double gap = n == 2 ? 328 : 230;
            for (int j = 0; j < n; j++) {
                Axis axis = axes.get(j);
                int label = axis.strata().stream().mapToInt(s -> width(s.label())).max().orElseThrow();
                int value = axis.strata().stream().mapToInt(s -> width(number(s.weight()))).max().orElseThrow();
                left[j] = j == 0 ? MARGIN : right[j - 1] + gap;
                right[j] = left[j] + Math.max(156, Math.max(label + value + 88, width(axis.name()) + 46));
            }
            double w = right[n - 1] + MARGIN, h = TOP + height + MARGIN;
            svg.write("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" + w + "\" height=\"" + h
                    + "\" viewBox=\"0 0 " + w + " " + h + "\" role=\"img\" aria-labelledby=\"title desc\""
                    + " font-family=\"Arial, Helvetica, sans-serif\">\n"
                    + "<title id=\"title\">Weighted paths across stages</title>\n"
                    + "<desc id=\"desc\">Ribbon thickness represents path weight. "
                    + "Colors follow the first stage. Each stage shows category totals.</desc>\n");
            rect(0, 0, w, h, "#ffffff");
            text(MARGIN, 35, "start", 21, INK, "Weighted paths");
            text(w - MARGIN, 34, "end", 13, MUTED, paths.size() + " paths   ·   Total weight " + number(total));
            for (int j = 0; j < n - 1; j++) {
                for (Flow flow : paths)
                    ribbon(right[j], left[j + 1], flow.bands()[j], flow.bands()[j + 1], flow.fill());
            }
            for (int j = 0; j < n; j++)
                axis(axes.get(j), left[j], right[j], j > 0, j + 1 < n);
            svg.write("</svg>\n");
        }

        private void axis(Axis axis, double x1, double x2, boolean incoming, boolean outgoing) throws IOException {
            text((x1 + x2) / 2, TOP - 28, "middle", 16, INK, axis.name());
            rect(x1, TOP - 16, x2 - x1, 1, "#CED9E3");
            double last = TOP - 12;
            for (int i = axis.strata().size() - 1; i >= 0; i--) {
                Stratum s = axis.strata().get(i);
                double center = y(s.band().mid());
                double labelY = Math.min(TOP + height - 12 - i * 24.0, Math.max(last + 24, center));
                last = labelY;
                if (incoming) node(x1, s, center, labelY, 1);
                if (outgoing) node(x2, s, center, labelY, -1);
                text(x1 + (incoming ? 33 : 0), labelY + 5, "start", 14, INK, s.label());
                text(x2 - (outgoing ? 33 : 0), labelY + 5, "end", 13, MUTED, number(s.weight()));
            }
        }

        private void node(double x, Stratum s, double center, double labelY, int direction) throws IOException {
            double top = y(s.band().max());
            double barHeight = s.weight() / total * height;
            // Confine dividers to the stratum, never covering its smaller neighbor.
            double pad = Math.min(0.8, barHeight * 0.06);
            rect(direction > 0 ? x : x - NODE, top + pad, NODE, barHeight - 2 * pad, s.color());
            if (Math.abs(labelY - center) > 1 || barHeight < 18) {
                svg.write("<path d=\"M " + (x + direction * NODE) + " " + center + " L "
                        + (x + direction * 28) + " " + labelY
                        + "\" stroke=\"" + GUIDE + "\" stroke-width=\"1\" fill=\"none\"/>\n");
            }
        }

        // Cubic connectors are a rendering choice. Both edges share the same
        // horizontal controls, so every ribbon preserves its weight throughout.
        private void ribbon(double x1, double x2, Band a, Band b, String fill) throws IOException {
            double d = (x2 - x1) * 0.42;
            double t1 = y(a.max()), t2 = y(b.max()), b1 = y(a.min()), b2 = y(b.min());
            svg.write("<path fill=\"" + fill + "\" fill-opacity=\"0.54\" d=\"M " + x1 + " " + t1
                    + " C " + (x1 + d) + " " + t1 + " " + (x2 - d) + " " + t2 + " " + x2 + " " + t2
                    + " L " + x2 + " " + b2 + " C " + (x2 - d) + " " + b2 + " " + (x1 + d) + " " + b1
                    + " " + x1 + " " + b1 + " Z\"/>\n");
        }

        private double y(double value) { return TOP + (1 - value / total) * height; }

        private static int width(String value) {
            return value.codePoints().map(c -> c > 127 || "WM@%&".indexOf(c) >= 0 ? 17 :
                    Character.isUpperCase(c) ? 13 : 9).sum();
        }

        private static String number(double value) {
            BigDecimal d = BigDecimal.valueOf(value).stripTrailingZeros();
            return value < 1e-5 || value >= 1e9 ? d.toString() : d.toPlainString();
        }

        private void rect(double x, double y, double w, double h, String color) throws IOException {
            svg.write("<rect x=\"" + x + "\" y=\"" + y + "\" width=\"" + w + "\" height=\""
                    + h + "\" fill=\"" + color + "\"/>\n");
        }

        private void text(double x, double y, String anchor, int size, String color, String value) throws IOException {
            String escaped = value.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                    .replace("\"", "&quot;").replace("'", "&apos;");
            svg.write("<text x=\"" + x + "\" y=\"" + y + "\" text-anchor=\"" + anchor
                    + "\" font-size=\"" + size + "\" fill=\"" + color + "\">" + escaped + "</text>\n");
        }
    }
}
