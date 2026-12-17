/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;

/** Exclusive observed intersections with UpSetR and ggupset ordering options. */
final class SetOverlap {
    private SetOverlap() {}

    private static final String GG_REVERSE = "ggupset-degree-reverse";

    private record Group(int mask, int count, String key) {
        int degree() { return Integer.bitCount(mask); }
    }

    static void run(Path input, Path dest, Map<String,String> opts, Map<String,Object> meta,
                    List<String> warnings) throws Exception {
        int limit = AnalysisFileSupport.positive(opts.getOrDefault("limit", "40"), "--limit");
        String order = opts.getOrDefault("order", "frequency");
        Comparator<Group> comparator = switch (order) {
            case "frequency" -> Comparator.comparingInt(Group::count).reversed().thenComparingInt(Group::mask);
            case "degree" -> Comparator.comparingInt(Group::degree).thenComparingInt(Group::mask);
            case GG_REVERSE -> Comparator.comparingInt(Group::degree)
                    .thenComparing(Comparator.comparingInt(Group::count).reversed());
            default -> throw new IOException("Choose frequency, degree or " + GG_REVERSE + " for --order");
        };

        // Store only observed patterns. The first selected column is the most significant bit.
        var members = new LinkedHashMap<String,Integer>();
        var counts = new LinkedHashMap<Integer,Integer>();
        List<String> names;
        int excluded = 0;
        try (var table = AnalysisFileSupport.open(input, "id")) {
            var header = table.getHeaderNames();
            if (header.size() < 3 || header.size() > 31 || !header.get(0).equals("id"))
                throw new IOException("Supply id followed by 2 to 30 membership columns");
            var available = header.subList(1, header.size());
            for (String name : available) checkLabel(name);
            names = opts.containsKey("sets")
                    ? Arrays.stream(opts.get("sets").split(",", -1)).map(String::strip).toList()
                    : List.copyOf(available);
            if (names.size() < 2 || !available.containsAll(names) || new HashSet<>(names).size() != names.size())
                throw new IOException("Choose at least two distinct membership columns with --sets");
            int[] bits = new int[header.size()];
            for (int j = 0; j < names.size(); j++)
                bits[header.indexOf(names.get(j))] = 1 << (names.size() - 1 - j);
            for (var row : table) {
                String id = AnalysisFileSupport.field(row, "id");
                int mask = 0;
                for (int j = 1; j < header.size(); j++) {
                    switch (row.get(j)) {
                        case "1" -> mask |= bits[j];
                        case "0" -> { }
                        default -> throw new IOException("Expected 0 or 1 in " + header.get(j)
                                + " at row " + row.getRecordNumber());
                    }
                }
                if (members.putIfAbsent(id, mask) != null)
                    throw new IOException("Duplicate id at row " + row.getRecordNumber());
                if (mask == 0) excluded++;
                else counts.merge(mask, 1, Integer::sum);
            }
        }
        if (members.isEmpty()) throw new IOException("Supply at least one membership row after the header");
        List<String> inputOrder = names;
        if (order.equals(GG_REVERSE) && !opts.containsKey("sets")) names = ggupsetOrder(inputOrder, counts);
        int[] outputBits = new int[names.size()];
        for (int i = 0; i < names.size(); i++)
            outputBits[i] = 1 << (names.size() - 1 - inputOrder.indexOf(names.get(i)));
        var groups = new ArrayList<Group>();
        counts.forEach((mask, count) -> groups.add(new Group(mask, count, key(mask, outputBits))));
        // ScaleUpset$transform orders unique combinations by degree and negative
        // frequency, then reverses the entire result, including first-occurrence ties.
        groups.sort(comparator);
        if (order.equals(GG_REVERSE)) Collections.reverse(groups);
        var shown = groups.subList(0, Math.min(limit, groups.size()));
        var displayed = new HashSet<Integer>();
        for (Group group : shown) displayed.add(group.mask());
        int[] sizes = new int[names.size()];
        var inclusive = new HashMap<Integer,Integer>();
        var disjoint = new HashMap<Integer,Integer>();
        int top = 1 << (names.size() - 1);
        int[] queries = counts.keySet().stream().mapToInt(Integer::intValue).sorted().toArray();
        sum(queries, 0, queries.length, top, counts, true, inclusive);
        sum(queries, 0, queries.length, top, counts, false, disjoint);
        try (var out = VariantScoreAnalysis.output(dest, "intersections.tsv", "key", "degree", "count",
                "displayed", "inclusive", "union")) {
            for (Group group : groups) {
                String key = group.key();
                for (int i = 0; i < sizes.length; i++)
                    if (key.charAt(i) == '1') sizes[i] += group.count();
                out.printRecord(key, group.degree(), group.count(), displayed.contains(group.mask()) ? 1 : 0,
                        inclusive.get(group.mask()), members.size() - excluded - disjoint.getOrDefault(group.mask(), 0));
            }
        }
        try (var out = VariantScoreAnalysis.output(dest, "sets.tsv", "set", "count")) {
            for (int i = 0; i < sizes.length; i++) out.printRecord(names.get(i), sizes[i]);
        }
        try (var out = VariantScoreAnalysis.output(dest, "members.tsv", "id", "key", "status")) {
            for (var row : members.entrySet()) {
                int mask = row.getValue();
                String status = mask == 0 ? "EXCLUDED_ALL_ZERO" : displayed.contains(mask) ? "DISPLAYED" : "UNPLOTTED";
                out.printRecord(row.getKey(), key(mask, outputBits), status);
            }
        }
        if (excluded > 0) warnings.add("Excluded " + excluded + " all-zero rows across the selected sets. "
                + "Review EXCLUDED_ALL_ZERO in members.tsv and check --sets.");
        if (shown.size() < groups.size()) warnings.add("Showing " + shown.size() + " of " + groups.size()
                + " intersections. Increase --limit for a wider plot or use the complete intersections.tsv.");
        meta.put("sets", names);
        meta.put("order", order);
        meta.put("limit", limit);
        meta.put("rows", members.size());
        meta.put("included", members.size() - excluded);
        meta.put("excluded_all_zero", excluded);
        meta.put("intersections", groups.size());
        meta.put("displayed", shown.size());
        try (var svg = Files.newBufferedWriter(dest.resolve("plot.svg"))) {
            new Plot(svg).draw(names, sizes, shown, groups.size(), members.size() - excluded, excluded);
        }
    }

    /**
     * Sparse subset sums for the observed combinations. Each set required by the query
     * must be present for an inclusive intersection or absent for a disjoint count.
     * A free bit folds matching suffixes together before recursing. At depth d the
     * total entries are bounded by min(2^d, 2^(sets-d)) times the number of groups,
     * without a square comparison matrix or an array of all 2^sets combinations.
     */
    private static void sum(int[] queries, int from, int to, int bit, Map<Integer,Integer> weights,
                            boolean present, Map<Integer,Integer> result) {
        if (from == to || weights.isEmpty()) return;
        if (bit == 0) {
            result.put(queries[from], weights.get(0));
            return;
        }
        int split = from;
        while (split < to && (queries[split] & bit) == 0) split++;
        var free = new HashMap<Integer,Integer>();
        var fixed = new HashMap<Integer,Integer>();
        for (var entry : weights.entrySet()) {
            int mask = entry.getKey();
            int suffix = mask & (bit - 1);
            if (from < split) free.merge(suffix, entry.getValue(), Integer::sum);
            if (split < to && ((mask & bit) != 0) == present) fixed.put(suffix, entry.getValue());
        }
        sum(queries, from, split, bit >>> 1, free, present, result);
        sum(queries, split, to, bit >>> 1, fixed, present, result);
    }

    // ggupset sorts each input list, then ranks sets by total membership,
    // stably retaining first appearance. Resolve simultaneous appearances by
    // Java string order (R uses locale collation). Keep unused TSV columns last.
    private static List<String> ggupsetOrder(List<String> names, Map<Integer,Integer> counts) {
        int n = names.size();
        int[] total = new int[n], first = new int[n];
        Arrays.fill(first, Integer.MAX_VALUE);
        int index = 0;
        for (var entry : counts.entrySet()) {
            for (int i = 0; i < n; i++) {
                if ((entry.getKey() & (1 << (n - 1 - i))) != 0) {
                    total[i] += entry.getValue();
                    first[i] = Math.min(first[i], index);
                }
            }
            index++;
        }
        return IntStream.range(0, n).boxed().sorted(Comparator.<Integer>comparingInt(i -> total[i]).reversed()
                .thenComparingInt(i -> first[i]).thenComparing(names::get)).map(names::get).toList();
    }

    private static String key(int mask, int[] bits) {
        StringBuilder key = new StringBuilder(bits.length);
        for (int bit : bits) key.append((mask & bit) == 0 ? '0' : '1');
        return key.toString();
    }

    private static void checkLabel(String name) throws IOException {
        if (name.isBlank() || name.codePoints().anyMatch(c -> Character.isISOControl(c) || c == 0xfffe || c == 0xffff))
            throw new IOException("Use nonblank set names without control characters");
    }

    /** Static, scalable vector output. Only text nodes contain input labels. */
    private record Plot(BufferedWriter svg) {
        private static final String INK = "#172c46", BLUE = "#265b86", TEAL = "#15796e";
        private static final String MUTED = "#51657b", PALE = "#c0cedb";
        private static final int BASE = 270, BAR = 186, ROW = 32, FIRST = BASE + ROW;

        void draw(List<String> names, int[] sizes, List<Group> shown, int total, int included, int excluded)
                throws IOException {
            int maxSize = Arrays.stream(sizes).max().orElse(0);
            int maxCount = shown.stream().mapToInt(Group::count).max().orElse(0);
            int label = names.stream().mapToInt(Plot::labelWidth).max().orElse(0);
            int sizeEnd = 184 + 8 * Integer.toString(maxSize).length();
            int x0 = sizeEnd + 34 + Math.max(112, label);
            // Bound panel width without shrinking text. Keep the same count scale
            // in every panel so that bars remain comparable across wrapped rows.
            int panels = shown.isEmpty() ? 1 : (shown.size() - 1) / 40 + 1;
            int columns = shown.isEmpty() ? 1 : (shown.size() - 1) / panels + 1;
            int col = Math.max(32, Math.max(7 * Integer.toString(maxCount).length() + 8, 260 / columns));
            long width = x0 + (long) columns * col + 24;
            int panelHeight = FIRST + ROW * names.size() + 4;
            long height = (long) panels * panelHeight;
            svg.write("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" aria-labelledby=\"title desc\""
                    + " width=\"" + width + "\" height=\"" + height + "\" viewBox=\"0 0 " + width + " " + height
                    + "\" font-family=\"Arial, Helvetica, sans-serif\">\n"
                    + "<title id=\"title\">Exclusive set intersections</title>\n"
                    + "<desc id=\"desc\">Each column counts members of exactly the marked sets. "
                    + "Horizontal bars include all intersections, including those outside the plot.</desc>\n");
            rect(0, 0, width, height, "#ffffff");
            for (int panel = 0; panel < panels; panel++) {
                int start = panel * columns;
                int end = start + Math.min(columns, shown.size() - start);
                String heading = panels == 1 ? "Intersection size"
                        : "Intersection size  ·  Columns " + (start + 1) + "–" + end;
                svg.write("<g transform=\"translate(0 " + (long) panel * panelHeight + ")\">\n");
                panel(names, sizes, shown.subList(start, end), shown.size(), total, included, excluded,
                        sizeEnd, x0, col, maxSize, maxCount, heading);
                svg.write("</g>\n");
            }
            svg.write("</svg>\n");
        }

        private void panel(List<String> names, int[] sizes, List<Group> shown, int displayed, int total,
                           int included, int excluded, int sizeEnd, int x0, int col, int maxSize,
                           int maxCount, String heading) throws IOException {
            int right = x0 + Math.max(1, shown.size()) * col;
            text(24, 35, "start", 22, INK, "Set intersections");
            text(24, 73, "start", 14, INK, included + " in the selected sets");
            text(24, 97, "start", 14, MUTED, excluded + " outside the selected sets");
            text(24, 121, "start", 14, MUTED, displayed + " of " + total + " intersections shown");
            dot(31, 166, true);
            text(46, 171, "start", 13, INK, "Member");
            dot(137, 166, false);
            text(152, 171, "start", 13, INK, "Absent");
            text(sizeEnd, BASE - 8, "end", 14, TEAL, "Set size");
            text(x0, 35, "start", 16, INK, heading);
            if (shown.isEmpty()) {
                text(x0, 145, "start", 14, MUTED, "No nonempty intersections");
            } else {
                long step = tick(maxCount);
                for (long n = 0; n <= maxCount; n += step) {
                    double y = BASE - BAR * (double) n / maxCount;
                    rect(x0, y, right - x0, 1, n == 0 ? MUTED : "#dce4ec");
                    text(x0 - 12, y + 4, "end", 12, MUTED, Long.toString(n));
                }
            }
            for (int i = 0; i < sizes.length; i++) {
                int y = FIRST + i * ROW;
                if (i % 2 == 0) rect(12, y - ROW / 2, right - 12, ROW, "#f0f5f9");
                double length = maxSize == 0 ? 0 : 148.0 * sizes[i] / maxSize;
                rect(sizeEnd - length, y - 7, length, 14, TEAL);
                text(sizeEnd - length - 8, y + 4, "end", 12, INK, Integer.toString(sizes[i]));
                text(x0 - 12, y + 5, "end", 14, INK, names.get(i));
            }
            for (int j = 0; j < shown.size(); j++) {
                Group group = shown.get(j);
                double x = x0 + (j + 0.5) * col;
                double h = BAR * (double) group.count() / maxCount;
                double w = Math.min(48, col * 0.64);
                rect(x - w / 2, BASE - h, w, h, BLUE);
                text(x, BASE - h - 8, "middle", 12, INK, Integer.toString(group.count()));
                String key = group.key();
                for (int i = 0; i < sizes.length; i++)
                    if (key.charAt(i) == '0') dot(x, FIRST + i * ROW, false);
                int start = key.indexOf('1'), end = key.lastIndexOf('1');
                if (end > start) rect(x - 1.5, FIRST + start * ROW, 3, (end - start) * ROW, INK);
                for (int i = start; i <= end; i++)
                    if (key.charAt(i) == '1') dot(x, FIRST + i * ROW, true);
            }
        }

        private static int labelWidth(String name) {
            return name.codePoints().map(c -> c > 127 || "WM@%&".indexOf(c) >= 0 ? 15 :
                    Character.isUpperCase(c) ? 11 : 9).sum();
        }

        private static long tick(int max) {
            long unit = 1;
            while (unit * 10 <= max / 4) unit *= 10;
            for (int factor : new int[]{1, 2, 5, 10})
                if (4 * unit * factor >= max) return unit * factor;
            return 10 * unit;
        }

        private void text(double x, double y, String anchor, int size, String color, String value) throws IOException {
            String escaped = value.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                    .replace("\"", "&quot;").replace("'", "&apos;");
            svg.write("<text x=\"" + x + "\" y=\"" + y + "\" text-anchor=\"" + anchor
                    + "\" font-size=\"" + size + "\" fill=\"" + color + "\">" + escaped + "</text>\n");
        }

        private void rect(double x, double y, double width, double height, String color) throws IOException {
            svg.write("<rect x=\"" + x + "\" y=\"" + y + "\" width=\"" + width + "\" height=\""
                    + height + "\" fill=\"" + color + "\"/>\n");
        }

        private void dot(double x, int y, boolean member) throws IOException {
            svg.write("<circle cx=\"" + x + "\" cy=\"" + y + "\" r=\"" + (member ? 6.5 : 3.5)
                    + "\" fill=\"" + (member ? INK : PALE) + "\"/>\n");
        }
    }
}
