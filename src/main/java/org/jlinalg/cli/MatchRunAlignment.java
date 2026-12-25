/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.TreeMap;

/**
 * Numerical alignment of retention times, following the hierarchical alignment
 * and Gaussian density ridge in Cox et al. (2014), PMC4159666, "Retention Time
 * Alignment and Identification Transfer". Landmark selection, linkage, grids,
 * bandwidths and monotonicity constraints are explicit implementation choices.
 * Neither identities nor intensities enter the calibration.
 */
final class MatchRunAlignment {
    private MatchRunAlignment() {}

    record Point(String run, String set, int fraction, int charge, double mass, double time) {}
    record Merge(int step, List<String> fixed, List<String> moving, double similarity, int landmarks,
                 String fixedRun, String movingRun) {}
    record Knot(int step, double time, double shift, double mapped) {}
    /** Both arrays are indexed by original observation. Separate components have unrelated time axes. */
    record Result(double[] aligned, int[] component, List<Merge> tree, List<Knot> knots) {}

    private record Row(int index, Point point) {}
    private record Edge(Run left, Run right, int count, double similarity) {}
    private record Anchor(double time, double delta) {}

    private static final class Run {
        final String name;
        final String set;
        final int fraction;
        final List<Row> rows = new ArrayList<>();
        List<Run> cluster = List.of(this);

        Run(Point p) {
            name = p.run;
            set = p.set;
            fraction = p.fraction;
        }

        boolean comparable(Run other) {
            return set.equals(other.set) && Math.abs((long) fraction - other.fraction) <= 1;
        }
    }

    static Result align(List<Point> points, double ppm, double window, int minimum) throws IOException {
        if (points == null || points.isEmpty() || minimum < 2 || !Double.isFinite(ppm) || ppm <= 0
                || !Double.isFinite(window) || window / 32 <= 0)
            throw new IOException("Supply observations, positive finite mass and time windows and at least two landmarks");
        if (points.size() > 2_000_000)
            throw new IOException("Alignment exceeds 2,000,000 features. Separate independent matching sets");
        var byName = new TreeMap<String,Run>();
        double[] times = new double[points.size()];
        int index = 0;
        for (Point p : points) {
            if (p == null || p.run == null || p.run.isBlank() || p.set == null || p.set.isBlank()
                    || p.charge < 1 || !Double.isFinite(p.mass) || p.mass <= 0
                    || !Double.isFinite(p.time) || p.time < 0)
                throw new IOException("Check run, set, charge, mass and time at observation " + (index + 1));
            Run run = byName.computeIfAbsent(p.run, key -> new Run(p));
            if (!run.set.equals(p.set) || run.fraction != p.fraction)
                throw new IOException("Supply one matching set and fraction for run " + p.run);
            if (byName.size() > 1024 || run.rows.size() >= 500_000)
                throw new IOException("Alignment supports at most 1,024 runs and 500,000 features per run");
            times[index] = p.time;
            run.rows.add(new Row(index++, p));
        }
        List<Run> runs = List.copyOf(byName.values());
        for (Run run : runs)
            run.rows.sort(Comparator.comparingInt((Row row) -> row.point.charge)
                    .thenComparingDouble(row -> row.point.mass).thenComparingDouble(row -> row.point.time));

        // Single linkage by Dice similarity. Recompute only selected edges to
        // avoid retaining all landmark pairs for every pair of runs.
        var edges = new ArrayList<Edge>();
        var search = new Search(ppm, window);
        for (int i = 0; i < runs.size(); i++) {
            Run a = runs.get(i);
            if (a.rows.size() < minimum) continue;
            for (int j = i + 1; j < runs.size(); j++) {
                Run b = runs.get(j);
                if (!a.comparable(b) || b.rows.size() < minimum) continue;
                int count = 0;
                for (int match : search.pairs(a, b)) if (match >= 0) count++;
                if (count >= minimum)
                    edges.add(new Edge(a, b, count, 2.0 * count / (a.rows.size() + b.rows.size())));
            }
        }
        edges.sort(Comparator.comparingDouble(Edge::similarity).reversed()
                .thenComparing(Comparator.comparingInt(Edge::count).reversed())
                .thenComparing(e -> e.left.name).thenComparing(e -> e.right.name));

        var tree = new ArrayList<Merge>();
        var knots = new ArrayList<Knot>();
        for (Edge edge : edges) {
            Run a = edge.left, b = edge.right;
            if (a.cluster == b.cluster) continue;
            // Keep the larger subtree fixed. Break ties by its first run.
            if (a.cluster.size() < b.cluster.size() || a.cluster.size() == b.cluster.size()
                    && a.cluster.get(0).name.compareTo(b.cluster.get(0).name) > 0) {
                a = edge.right;
                b = edge.left;
            }
            int step = tree.size() + 1;
            tree.add(new Merge(step, names(a), names(b), edge.similarity, edge.count, a.name, b.name));
            int[] matches = search.pairs(b, a);
            Anchor[] anchors = new Anchor[edge.count];
            int n = 0;
            for (int i = 0; i < matches.length; i++) if (matches[i] >= 0) {
                double x = times[b.rows.get(i).index], y = times[a.rows.get(matches[i]).index];
                anchors[n++] = new Anchor(x, finite(y - x));
            }
            // Use the latest transformed coordinates, but the original reciprocal matches.
            List<Knot> curve = calibrate(step, anchors, window);
            knots.addAll(curve);
            for (Run run : b.cluster) for (Row row : run.rows)
                times[row.index] = finite(transform(curve, times[row.index]));
            List<Run> merged = new ArrayList<>(a.cluster);
            merged.addAll(b.cluster);
            merged.sort(Comparator.comparing(r -> r.name));
            for (Run run : merged) run.cluster = merged;
        }
        int[] component = new int[times.length];
        int id = 0;
        for (Run run : runs) if (run.cluster.get(0) == run) {
            id++;
            for (Run member : run.cluster) for (Row row : member.rows) component[row.index] = id;
        }
        return new Result(times, component, List.copyOf(tree), List.copyOf(knots));
    }

    private static List<String> names(Run run) {
        return run.cluster.stream().map(r -> r.name).toList();
    }

    private static double finite(double value) throws IOException {
        if (!Double.isFinite(value)) throw new IOException("Alignment overflow. Check retention time units and range");
        return value;
    }

    /** Mutual nearest neighbors, ordered by mass error then absolute raw time error. Exact ties are ambiguous. */
    private static final class Nearest {
        final int[] index;
        final double[] error;
        final double[] distance;
        Nearest(int size) {
            index = new int[size];
            Arrays.fill(index, -1);
            error = new double[size];
            Arrays.fill(error, Double.POSITIVE_INFINITY);
            distance = new double[size];
        }
        void offer(int i, int j, double ppm, double dt) {
            if (ppm < error[i] || ppm == error[i] && dt < distance[i]) {
                index[i] = j;
                error[i] = ppm;
                distance[i] = dt;
            } else if (ppm == error[i] && dt == distance[i]) {
                index[i] = -1;
            }
        }
    }

    private static double error(Point x, Point y) {
        return Math.abs(x.mass - y.mass) / Math.min(x.mass, y.mass) * 1e6;
    }

    private static final class Search {
        final double ppm, window;
        long candidates;
        Search(double ppm, double window) {
            this.ppm = ppm;
            this.window = window;
        }

        // Use the exact same inclusive boundary test for locating and scanning a mass range.
        int lower(List<Row> rows, Point p) {
            int lo = 0, hi = rows.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                Point q = rows.get(mid).point;
                if (q.charge < p.charge || q.charge == p.charge && q.mass < p.mass && error(q, p) > ppm)
                    lo = mid + 1;
                else hi = mid;
            }
            return lo;
        }

        int[] pairs(Run a, Run b) throws IOException {
            Nearest left = new Nearest(a.rows.size()), right = new Nearest(b.rows.size());
            for (int i = 0; i < a.rows.size(); i++) {
                Point p = a.rows.get(i).point;
                for (int j = lower(b.rows, p); j < b.rows.size(); j++) {
                    Point q = b.rows.get(j).point;
                    if (p.charge != q.charge) break;
                    double e = error(p, q);
                    if (e > ppm) break;
                    if (++candidates > 50_000_000)
                        throw new IOException("More than 50 million alignment candidates. Check mass units, ppm and matching sets");
                    double dt = Math.abs(p.time - q.time);
                    if (dt > window) continue;
                    left.offer(i, j, e, dt);
                    right.offer(j, i, e, dt);
                }
            }
            for (int i = 0; i < left.index.length; i++) {
                int j = left.index[i];
                if (j >= 0 && right.index[j] != i) left.index[i] = -1;
            }
            return left.index;
        }
    }

    /**
     * Smooth on (moving time, fixed time minus moving time). Sample up to 65 empirical quantiles.
     * The Gaussian kernels have finite numerical support at four standard deviations.
     * A coarse grid locates the dominant vertical mode, then mean shift refines its position.
     */
    private static List<Knot> calibrate(int step, Anchor[] anchors, double window) throws IOException {
        Arrays.sort(anchors, Comparator.comparingDouble(Anchor::time).thenComparingDouble(Anchor::delta));
        int n = anchors.length, size = Math.min(n, 65);
        double min = anchors[0].delta, max = min;
        for (Anchor a : anchors) {
            min = Math.min(min, a.delta);
            max = Math.max(max, a.delta);
        }
        double timeWidth = finite(anchors[n - 1].time - anchors[0].time) / 40;
        double range = finite(max - min);
        double width = Math.max(window / 32, range / 192);
        double[] grid = new double[1 + (int) Math.ceil(range / width)];
        double[] x = new double[size], y = new double[size], weights = new double[n];
        int count = 0;
        for (int k = 0; k < size; k++) {
            int i = k * (n - 1) / (size - 1);
            double q = anchors[i].time;
            if (count > 0 && q == x[count - 1]) continue;
            x[count] = q;
            double hx = Math.max(timeWidth, radius(anchors, i) / 2);
            double shift = range == 0 ? min : ridge(anchors, q, hx, min, width, grid, weights);
            y[count++] = finite(.99 * q + shift);
        }
        // Project mapped times onto slopes >= .01, avoiding folds even for noisy landmarks.
        monotone(y, count);
        List<Knot> curve = new ArrayList<>(count);
        for (int i = 0; i < count; i++) {
            double mapped = finite(range == 0 ? x[i] + min : y[i] + .01 * x[i]);
            if (i > 0 && mapped < curve.get(i - 1).mapped)
                throw new IOException("Calibration lost ordering. Check retention time precision");
            curve.add(new Knot(step, x[i], range == 0 ? min : finite(mapped - x[i]), mapped));
        }
        return curve;
    }

    /** Include up to the seven nearest landmarks at two horizontal bandwidths. */
    private static double radius(Anchor[] a, int i) {
        double x = a[i].time, distance = 0;
        int lo = i - 1, hi = i + 1;
        for (int j = 1; j < Math.min(a.length, 7); j++) {
            double left = lo < 0 ? Double.POSITIVE_INFINITY : x - a[lo].time;
            double right = hi == a.length ? Double.POSITIVE_INFINITY : a[hi].time - x;
            if (left <= right) { distance = left; lo--; }
            else { distance = right; hi++; }
        }
        return distance;
    }

    private static double ridge(Anchor[] a, double q, double hx, double min, double hd,
                                double[] grid, double[] weights) throws IOException {
        Arrays.fill(grid, 0);
        int first = a.length, last = -1;
        for (int i = 0; i < a.length; i++) {
            double u = hx == 0 ? 0 : (a[i].time - q) / hx;
            if (Math.abs(u) > 4) continue;
            if (i < first) first = i;
            last = i;
            double w = Math.exp(-.5 * u * u);
            weights[i] = w;
            double pos = (a[i].delta - min) / hd;
            int low = Math.max(0, (int) Math.ceil(pos - 4));
            int high = Math.min(grid.length - 1, (int) Math.floor(pos + 4));
            for (int j = low; j <= high; j++) {
                double v = j - pos;
                grid[j] += w * Math.exp(-.5 * v * v);
            }
        }
        int best = 0;
        for (int j = 1; j < grid.length; j++) if (grid[j] > grid[best]) best = j;
        double mode = finite(min + best * hd);
        for (int iter = 0; iter < 24; iter++) {
            double sum = 0, step = 0;
            // Horizontal support is a contiguous interval in sorted moving time.
            for (int i = first; i <= last; i++) {
                double v = (a[i].delta - mode) / hd;
                if (Math.abs(v) > 4) continue;
                double w = weights[i] * Math.exp(-.5 * v * v);
                sum += w;
                step += v * w;
            }
            if (!(sum > 0)) throw new IOException("Empty density ridge. Check landmark precision and time range");
            double move = step / sum;
            mode = finite(mode + move * hd);
            if (Math.abs(move) <= 1e-9) break;
        }
        return mode;
    }

    /** Equal-weight pool-adjacent-violators regression on the knot grid. */
    private static void monotone(double[] y, int n) {
        int[] size = new int[n];
        int blocks = 0;
        for (int i = 0; i < n; i++) {
            y[blocks] = y[i];
            size[blocks++] = 1;
            while (blocks > 1 && y[blocks - 2] > y[blocks - 1]) {
                int b = --blocks;
                size[b - 1] += size[b];
                y[b - 1] += (y[b] - y[b - 1]) * ((double) size[b] / size[b - 1]);
            }
        }
        int end = n;
        while (blocks > 0) {
            int b = --blocks;
            Arrays.fill(y, end - size[b], end, y[b]);
            end -= size[b];
        }
    }

    /** Constant shift outside the landmark span. This common coordinate may extend below zero. */
    private static double transform(List<Knot> curve, double time) {
        int lo = 0, hi = curve.size() - 1;
        if (time <= curve.get(lo).time) return time + curve.get(lo).shift;
        if (time >= curve.get(hi).time) return time + curve.get(hi).shift;
        while (lo + 1 < hi) {
            int mid = (lo + hi) >>> 1;
            if (curve.get(mid).time <= time) lo = mid;
            else hi = mid;
        }
        Knot a = curve.get(lo), b = curve.get(hi);
        if (a.shift == b.shift) return time + a.shift;
        double u = (time - a.time) / (b.time - a.time);
        return a.mapped + u * (b.mapped - a.mapped);
    }
}
