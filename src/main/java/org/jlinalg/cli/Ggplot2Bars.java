/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.cli.Ggplot2Layer.Mark;
import org.jlinalg.cli.Ggplot2Table.Row;

/** Vertical stat_count and stat_identity bars on ordinary Cartesian scales. */
final class Ggplot2Bars {
    private Ggplot2Bars() {}

    private static final double EPS = Math.sqrt(Math.ulp(1.0));
    private record Group(int panel, int group) {}
    private record Slot(int panel, double x, boolean negative) {}

    static List<Mark> calculate(String geom, Ggplot2Table t, Map<String,String> options,
                                List<String> warnings) throws IOException {
        boolean count = switch (geom) {
            case "bar" -> true;
            case "col" -> false;
            default -> throw new IOException("Use --geom bar for counts or --geom col for supplied heights.");
        };
        if (t.y.factor || !t.x.transform.equals("identity") || !t.y.transform.equals("identity")
                || options.containsKey("x-limits") || options.containsKey("y-limits"))
            throw new IOException("Native bars require numeric heights and identity x and y scales without limits. "
                    + "Use render-original for transformed scales or limits.");
        String position = options.getOrDefault("position", "stack");
        if (!Set.of("stack","fill","identity","dodge").contains(position))
            throw new IOException("Choose --position stack, fill, identity or dodge.");
        boolean stack = position.equals("stack") || position.equals("fill");
        if (!stack && options.containsKey("reverse-stack"))
            throw new IOException("Use --reverse-stack only with --position stack or fill.");
        boolean reverse = switch (options.getOrDefault("reverse-stack","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Choose --reverse-stack true or false.");
        };
        boolean old = switch (options.getOrDefault("stat-version","4.0.3")) {
            case "3.4.2" -> true;
            case "4.0.3" -> false;
            default -> throw new IOException("Choose --stat-version 4.0.3 or 3.4.2.");
        };
        var marks = count ? counts(t.rows, warnings) : columns(t.rows);
        if (marks.isEmpty()) throw new IOException("No bars remain. Supply at least one nonmissing x value.");
        double width = width(marks, options.get("bar-width"), count, old);
        Map<Slot,List<Mark>> slots = new LinkedHashMap<>();
        for (Mark m : marks) {
            m.barX = m.x;
            m.y = m.barValue;
            m.ymin = Math.min(0, m.y);
            m.ymax = Math.max(0, m.y);
            bounds(m, width);
            if (!position.equals("identity")) {
                var key = new Slot(m.panel, m.x, stack && m.y < 0);
                slots.computeIfAbsent(key, k -> new ArrayList<>()).add(m);
            }
        }
        if (position.equals("identity")) return marks;
        // Position adjustments run separately by panel. Retain row order within each panel.
        marks.sort(Comparator.comparingInt(m -> m.panel));
        int undefined = 0;
        for (List<Mark> slot : slots.values()) {
            if (!stack) dodge(slot);
            else if (!stack(slot, reverse, position.equals("fill"), old)) undefined++;
        }
        if (undefined > 0) warnings.add(undefined + " stacks have zero total. In ggplot2 3.4.2 fill produces "
                + "undefined coordinates there. Supply nonzero heights or choose --position stack.");
        return marks;
    }

    private static List<Mark> columns(List<Row> rows) throws IOException {
        var result = new ArrayList<Mark>(rows.size());
        for (Row r : rows) {
            if (!Double.isFinite(r.x()) || !Double.isFinite(r.y()))
                throw new IOException("Missing col coordinates at data row " + r.index()
                        + ". Supply finite x and y values, remove incomplete rows or use render-original.");
            Mark m = new Mark(r);
            if (m.x == 0) m.x = 0; // Collapse signed zero to a single collision slot.
            m.barValue = r.y();
            m.barRows = 1;
            result.add(m);
        }
        return result;
    }

    private static List<Mark> counts(List<Row> rows, List<String> warnings) throws IOException {
        // stat_count computes prop across x within each panel/group, before position adjustments.
        var groups = new TreeMap<Group,SortedMap<Double,Mark>>(
                Comparator.comparingInt(Group::panel).thenComparingInt(Group::group));
        int missingX = 0, missingWeight = 0;
        for (Row r : rows) {
            if (!Double.isFinite(r.x())) { missingX++; continue; }
            var bins = groups.computeIfAbsent(new Group(r.panel(),r.group()), k -> new TreeMap<>());
            Mark first = bins.isEmpty() ? null : bins.get(bins.firstKey());
            if (first != null && (!first.fill.equals(r.fill()) || !first.colour.equals(r.colour())))
                throw new IOException("Colour or fill varies within a stat_count group. "
                        + "Map constant group-level aesthetics or use render-original.");
            double x = r.x() == 0 ? 0 : r.x();
            Mark m = bins.computeIfAbsent(x, k -> {
                Mark bin = new Mark(r);
                bin.x = k;
                bin.count = 0;
                return bin;
            });
            m.barRows++;
            if (Double.isNaN(r.weight())) missingWeight++;
            else m.count = sum(m.count, r.weight());
        }
        if (missingX > 0) warnings.add(missingX + " rows with missing x were excluded before counting.");
        if (missingWeight > 0) warnings.add(missingWeight + " missing weights were ignored in sums. "
                + "Their rows remain in barRows and their x bins are retained.");
        int undefined = 0;
        var result = new ArrayList<Mark>();
        for (var bins : groups.values()) {
            double total = 0;
            for (Mark m : bins.values()) total = sum(total, Math.abs(m.count));
            if (total == 0) undefined++;
            for (Mark m : bins.values()) {
                m.prop = m.count / total;
                m.barValue = m.count;
                result.add(m);
            }
        }
        if (undefined > 0) warnings.add(undefined + " stat_count groups have zero total absolute count. "
                + "Their prop values are undefined. Check the supplied weights.");
        return result;
    }

    private static double width(List<Mark> marks, String requested, boolean count, boolean old) throws IOException {
        if (requested != null) {
            if (!Ggplot2Table.Axis.numeric(requested) || !(Double.parseDouble(requested) > 0))
                throw new IOException("Supply a finite positive --bar-width in x units.");
            return Double.parseDouble(requested);
        }
        // StatCount uses pooled x including zero. GeomCol omits zero and, since 4.0,
        // uses the smallest within-panel resolution instead of pooling all x values.
        Map<Integer,SortedSet<Double>> coords = new HashMap<>();
        for (Mark m : marks)
            coords.computeIfAbsent(count || old ? 0 : m.panel, k -> new TreeSet<>()).add(m.x);
        double resolution = Double.POSITIVE_INFINITY;
        for (var xs : coords.values()) {
            double scale = Math.min(Math.abs(xs.first()), Math.abs(xs.last()));
            if (xs.size() == 1 || xs.last() - xs.first() < scale * 1000 * Math.ulp(1.0)) {
                resolution = Math.min(resolution, 1);
                continue;
            }
            if (count) xs.add(0.0);
            double step = Double.POSITIVE_INFINITY, previous = xs.first();
            for (double x : xs) {
                double gap = x - previous;
                if (gap > (old ? 0 : EPS)) step = Math.min(step, gap);
                previous = x;
            }
            resolution = Math.min(resolution, step == Double.POSITIVE_INFINITY ? 1 : step);
        }
        return 0.9 * resolution;
    }

    private static void bounds(Mark m, double width) throws IOException {
        m.xmin = m.x - width / 2;
        m.xmax = m.x + width / 2;
        if (!Double.isFinite(m.xmin) || !Double.isFinite(m.xmax) || !(m.xmin < m.xmax))
            throw new IOException("Bar bounds cannot be represented. Rescale x or adjust --bar-width.");
    }

    private static double sum(double a, double b) throws IOException {
        double total = a + b;
        if (!Double.isFinite(total)) throw new IOException("Nonfinite bar total. Rescale heights or weights.");
        return total;
    }

    private static void dodge(List<Mark> slot) throws IOException {
        // Equal group IDs share the same local slot. Empty levels leave no gaps.
        slot.sort(Comparator.comparingInt(m -> m.group));
        long n = slot.stream().mapToInt(m -> m.group).distinct().count();
        if (n == 1) return;
        double width = slot.get(0).xmax - slot.get(0).xmin;
        int rank = 0, previous = 0;
        for (Mark m : slot) {
            if (rank == 0 || previous != m.group) rank++;
            previous = m.group;
            m.x += width * ((rank - 0.5) / n - 0.5);
            bounds(m, width / n);
        }
    }

    /** Returns false for the older release's undefined zero-total fill. */
    private static boolean stack(List<Mark> slot, boolean reverse, boolean fill, boolean old) throws IOException {
        Comparator<Mark> byGroup = Comparator.comparingInt(m -> m.group);
        slot.sort(reverse ? byGroup : byGroup.reversed()); // Stable for repeated col rows.
        double height = 0;
        for (Mark m : slot) {
            double next = sum(height, m.barValue);
            m.ymin = Math.min(height, next);
            m.ymax = Math.max(height, next);
            height = next;
        }
        double total = Math.abs(height);
        double divisor = fill && (old || total > EPS) ? total : 1;
        for (Mark m : slot) {
            m.ymin /= divisor;
            m.ymax /= divisor;
            m.y = m.ymax; // vjust=1 also selects the upper edge of negative segments.
        }
        return divisor != 0;
    }
}
