/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Reconcile P144 protein groups with published points, withholding log P from matching. */
final class MaxQuantFigure {
    private MaxQuantFigure() {}
    private static final Pattern GN = Pattern.compile("(?:^|\\s)GN=([^\\s;]+)");

    private record Point(int row, String name, double logp, double effect) {}
    private record Group(int id, String proteins, String name, String gn, PerseusStatistics.Test test) {}
    private record Match(String kind, Group group, List<Group> candidates) {}

    private static String label(String s) throws IOException {
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check whitespace in figure and protein group labels");
        return s;
    }

    private static double number(String s) throws IOException {
        if (!s.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?"))
            throw new IOException("Invalid decimal value " + s);
        double d = Double.parseDouble(s);
        if (!Double.isFinite(d)) throw new IOException("Expected a finite value");
        return d;
    }

    private static double tolerance(Map<String,String> options, String key, String fallback) throws IOException {
        double value = number(options.getOrDefault(key, fallback));
        if (value < 0) throw new IOException("Use a nonnegative --" + key);
        return value;
    }

    private static Point point(int row, String name, String p, String effect) throws IOException {
        double logp = number(p);
        if (logp < 0) throw new IOException("Negative logp1 in row " + row);
        return new Point(row, label(name), logp, number(effect));
    }

    private static List<Point> points(Path path) throws IOException {
        var result = new ArrayList<Point>();
        if (path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".xlsx")) {
            for (var r : MaxQuantWorkbook.read(path)) result.add(point(r.row(), r.name(), r.logp(), r.logfc()));
        } else {
            try (var t = new MaxQuantTable(path)) {
                t.need("Name", "logp1", "logFC1");
                while (t.next()) result.add(point(result.size()+2, t.get("Name"), t.get("logp1"), t.get("logFC1")));
            }
        }
        if (result.isEmpty()) throw new IOException("Empty figure table");
        return result;
    }

    private static String firstGene(String proteins, String headers) {
        String first = headers.split(";", 2)[0];
        String[] parts = first.split("\\|", 3);
        if (parts.length != 3 || !Set.of("sp", "tr").contains(parts[0])
                || !proteins.split(";", 2)[0].equals(parts[1])) return "";
        var fields = GN.matcher(parts[2]);
        if (!fields.find()) return "";
        String name = fields.group(1);
        return fields.find() ? "" : name;
    }

    private static List<Group> groups(Path path, Map<Integer,PerseusStatistics.Test> tests) throws IOException {
        var result = new ArrayList<Group>();
        try (var t = new MaxQuantTable(path)) {
            t.need("Gene names", "Fasta headers", "Protein IDs", "id");
            while (t.next()) {
                int id = t.id("id");
                var test = tests.get(id);
                if (test == null) continue;
                String proteins = t.token("Protein IDs");
                result.add(new Group(id, proteins, label(t.get("Gene names")),
                        firstGene(proteins, t.get("Fasta headers")), test));
            }
        }
        if (result.size() != tests.size()) throw new IOException("Group membership changed");
        return result;
    }

    private static void add(Map<String,List<Group>> index, String name, Group g) {
        index.computeIfAbsent(name, k -> new ArrayList<>()).add(g);
    }

    // A difference array counts reverse links without materializing a dense tie block.
    private static final class Window {
        final List<Group> sorted;
        final int[] changes;

        Window(List<Group> sorted) {
            this.sorted = sorted;
            sorted.sort(Comparator.comparingDouble(g -> g.test.difference()));
            changes = new int[sorted.size()+1];
        }

        private int bound(double effect, double tolerance, boolean upper) {
            int lo = 0, hi = sorted.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                double delta = sorted.get(mid).test.difference() - effect;
                if (upper ? delta <= tolerance : delta < -tolerance) lo = mid+1;
                else hi = mid;
            }
            return lo;
        }

        List<Group> candidates(double effect, double tolerance) {
            int lo = bound(effect, tolerance, false), hi = bound(effect, tolerance, true);
            changes[lo]++;
            changes[hi]--;
            return sorted.subList(lo, hi);
        }

        void accumulate(Map<Integer,Integer> degrees) {
            int active = 0;
            for (int i = 0; i < sorted.size(); i++) {
                active += changes[i];
                degrees.merge(sorted.get(i).id, active, Integer::sum);
            }
        }
    }

    private static Map<Integer,Match> link(List<Group> groups, List<Point> points, double tolerance) {
        var byName = new HashMap<String,List<Group>>();
        var frequencies = new HashMap<String,Integer>();
        for (var g : groups) add(byName, g.name, g);
        for (var p : points) frequencies.merge(p.name, 1, Integer::sum);
        var matches = new HashMap<Integer,Match>();
        var reserved = new HashSet<Integer>();
        for (var p : points) {
            var literal = byName.getOrDefault(p.name, List.of());
            if (!p.name.isEmpty() && frequencies.get(p.name) == 1 && literal.size() == 1) {
                Group g = literal.get(0);
                matches.put(p.row, new Match("UNIQUE_NAME", g, literal));
                reserved.add(g.id);
            }
        }

        var names = new HashMap<String,List<Group>>();
        for (var g : groups) {
            if (reserved.contains(g.id)) continue;
            if (!g.name.isEmpty() || g.gn.isEmpty()) add(names, g.name, g);
            if (!g.gn.isEmpty() && !g.gn.equals(g.name)) add(names, g.gn, g);
        }
        var windows = new HashMap<String,Window>();
        names.forEach((key, value) -> windows.put(key, new Window(value)));
        var choices = new HashMap<Integer,List<Group>>();
        for (var p : points) {
            if (matches.containsKey(p.row)) continue;
            var window = windows.get(p.name);
            choices.put(p.row, window == null ? List.of() : window.candidates(p.effect, tolerance));
        }
        var reverse = new HashMap<Integer,Integer>();
        windows.values().forEach(w -> w.accumulate(reverse));
        for (var p : points) {
            if (matches.containsKey(p.row)) continue;
            var candidates = choices.get(p.row);
            if (candidates.size() != 1 || reverse.get(candidates.get(0).id) != 1) {
                matches.put(p.row, new Match(candidates.isEmpty() ? "UNMATCHED" : "AMBIGUOUS", null, candidates));
                continue;
            }
            Group g = candidates.get(0);
            String kind = p.name.isEmpty() ? "NUMERIC_ONLY" : p.name.equals(g.name) ? "REPEATED_NAME" : "FIRST_GN";
            matches.put(p.row, new Match(kind, g, candidates));
        }
        return matches;
    }

    private static double logp(Group g) {
        return g.test.se() == 0 || g.test.p() <= 0 ? Double.NaN : -Math.log10(g.test.p());
    }

    private static String value(double d) {
        return !Double.isFinite(d) ? "NA" : d == 0 ? "0.0" : Double.toString(d);
    }

    private static String check(double error, double tolerance) {
        return !Double.isFinite(error) ? "NA" : error <= tolerance ? "PASS" : "FAIL";
    }

    static void analyze(Map<String,String> options, Map<String,Path> files, Path out,
                        Map<String,Long> totals, List<String> warnings, Map<String,Object> manifest) throws IOException {
        double tolerance = tolerance(options, "effect-tolerance", "0.0000024");
        double pTolerance = tolerance(options, "logp-tolerance", "0.005");
        manifest.put("effect_tolerance", tolerance);
        manifest.put("logp_tolerance", pTolerance);
        Path source = files.get("groups");
        var groups = groups(source, MaxQuantEffects.figure(source, manifest, totals));
        var points = points(files.get("figure"));
        var matches = link(groups, points, tolerance);
        var used = new HashMap<Integer,Integer>();
        long effectFailures = 0, pFailures = 0, unavailable = 0;
        for (String key : List.of("UNIQUE_NAME", "REPEATED_NAME", "FIRST_GN", "NUMERIC_ONLY", "AMBIGUOUS", "UNMATCHED"))
            totals.put(key, 0L);
        try (var table = output(out, "figure.tsv", "figure_row", "Name", "logFC1", "logp1", "match",
                "candidates", "group_id", "protein_ids", "gene_names", "first_gn", "effect", "logp",
                "effect_error", "logp_error", "effect_status", "logp_status")) {
            for (var p : points) {
                Match match = matches.get(p.row);
                totals.merge(match.kind, 1L, Long::sum);
                Group g = match.group;
                if (g == null) {
                    table.printRecord(p.row, p.name, p.effect, p.logp, match.kind, match.candidates.size(),
                            "", "", "", "", "NA", "NA", "NA", "NA", "NA", "NA");
                    continue;
                }
                if (used.put(g.id, p.row) != null) throw new IOException("Repeated assignment for group " + g.id);
                double score = logp(g), d = Math.abs(g.test.difference()-p.effect), e = Math.abs(score-p.logp);
                if (d > tolerance) effectFailures++;
                if (!Double.isFinite(score)) unavailable++;
                else if (e > pTolerance) pFailures++;
                table.printRecord(p.row, p.name, p.effect, p.logp, match.kind, 1, g.id, g.proteins, g.name, g.gn,
                        g.test.difference(), value(score), d, value(e), check(d, tolerance), check(e, pTolerance));
            }
        }
        try (var panel = output(out, "panel.tsv", "group_id", "protein_ids", "gene_names", "first_gn",
                "effect", "logp", "figure_row", "match")) {
            for (var g : groups) {
                Integer row = used.get(g.id);
                panel.printRecord(g.id, g.proteins, g.name, g.gn, g.test.difference(), value(logp(g)),
                        row == null ? "" : row, row == null ? "UNPAIRED" : matches.get(row).kind);
            }
        }
        totals.put("figure_rows", (long) points.size());
        totals.put("comparisons", (long) used.size());
        totals.put("unpaired_groups", (long) groups.size() - used.size());
        totals.put("effect_failures", effectFailures);
        totals.put("logp_failures", pFailures);
        totals.put("logp_unavailable", unavailable);
        warnings.add("WARNING. P144 sensitivity analysis. Verify all ten channels, channel order and the complete-panel "
                + "assumption. The two-sided t-test P is unadjusted. Do not infer permutation FDR.");
        warnings.add("WARNING. Only UNIQUE_NAME pairs are independent of the effect screen. Check FIRST_GN and "
                + "REPEATED_NAME candidates against identifiers. NUMERIC_ONLY cannot establish identity.");
        if (used.size() < points.size() || used.size() < groups.size())
            warnings.add("WARNING. Review unmatched or ambiguous figure rows and unpaired panel entries before use.");
        if (effectFailures + pFailures + unavailable > 0)
            warnings.add("WARNING. Check figure.tsv for " + effectFailures + " effect and " + pFailures
                    + " log P differences outside tolerance and " + unavailable
                    + " unavailable log P values (zero standard error or numerical underflow).");
    }
}
