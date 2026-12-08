/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import java.util.concurrent.ConcurrentHashMap;

/** Region and site statistics for complete methylation fractions, following metilene 0.2-8. */
final class MetileneTests {
    record Site(int pos, double[][] values) {}
    record Statistics(double meanA, double meanB, double mw, double ks) {}
    private static final Map<Integer, double[]> EXACT = new ConcurrentHashMap<>();

    static Statistics calculate(List<Site> sites, boolean region) {
        int sitesCount = sites.size();
        int[] sizes = new int[2];
        double[] means = new double[2];
        double[] correlations = new double[2];
        double[][] scores = new double[2][];
        for (int g = 0; g < 2; g++) {
            int samples = sites.get(0).values[g].length;
            sizes[g] = Math.multiplyExact(sitesCount, samples);
            double[] sorted = new double[sizes[g]];
            int i = 0;
            double posSum = 0;
            for (Site site : sites) {
                for (double value : site.values[g]) {
                    sorted[i++] = value;
                    means[g] += value;
                    posSum += site.pos;
                }
            }
            means[g] /= sizes[g];
            if (region) {
                double center = posSum / sizes[g], xy = 0, xx = 0, yy = 0;
                for (Site site : sites) {
                    double dx = site.pos - center;
                    for (double value : site.values[g]) {
                        double dy = value - means[g];
                        xy += dx * dy;
                        xx += dx * dx;
                        yy += dy * dy;
                    }
                }
                double degrees = sizes[g]-1.0;
                correlations[g] = (xy/degrees) / Math.sqrt((xx/degrees)*(yy/degrees));
            }
            Arrays.sort(sorted);
            scores[g] = sorted;
        }
        // Count the A>B pairs, awarding half a pair to ties. Values are nonnegative.
        double pairs = 0;
        int below = 0, atMost = 0;
        for (double a : scores[0]) {
            while (below < sizes[1] && scores[1][below] < a) below++;
            while (atMost < sizes[1] && scores[1][atMost] <= a) atMost++;
            pairs += (below + (double) atMost) / 2;
        }
        double mw = mannWhitney(sizes[0], sizes[1], pairs);
        double ks = Double.NaN;
        if (region) {
            double distance = quadrantDistance(sites, scores, sizes);
            double s = Math.sqrt((double) sizes[0] * sizes[1] / (sizes[0] + (double) sizes[1]));
            double corr = Math.sqrt(1 - (correlations[0]*correlations[0] + correlations[1]*correlations[1]) / 2);
            ks = kolmogorov(distance * s / (1 + corr * (.25 - .75 / s)));
        }
        return new Statistics(means[0], means[1], mw, ks);
    }

    static boolean largeVariance(long m, long n) {
        return (double)m*n*(m+n+1) > 4294967295.0;
    }

    private static double mannWhitney(int m, int n, double pairs) {
        double product = (double) m * n;
        long u = (long) Math.min(pairs, product - pairs);
        if (m <= 13 && n <= 13) {
            int key = Math.min(m, n)*16 + Math.max(m, n);
            return EXACT.computeIfAbsent(key, k -> exactLowerTails(k / 16, k % 16))[(int) u];
        }
        double scale = product * (m+(double)n+1);
        double z = (u - product/2) / Math.sqrt(scale/12);
        if (Math.abs(z) > 40) return z < 0 ? 0 : 1;
        double normalized = z / Math.sqrt(2);
        double x = normalized*normalized;
        if (x == 0) return 1;
        // The source uses its lower gamma series and six-term Lanczos log-Gamma(1/2).
        double term = 2, sum = term;
        for (int i = 1; i <= 10000 && Math.abs(term/sum) > 1e-15; i++) {
            term *= x / (.5 + i);
            sum += term;
        }
        double erf = sum * Math.exp(.5 * Math.log(x) - LOG_GAMMA_HALF - x);
        return Math.min(1, 1 + (z < 0 ? -erf : erf));
    }

    private static final double LOG_GAMMA_HALF = logGammaHalf();
    private static double logGammaHalf() {
        double[] c = {76.18009172947146, -86.50532032941677, 24.01409824083091,
                      -1.231739572450155, .001208650973866179, -.000005395239384953};
        double sum = 1.000000000190015;
        for (int i = 0; i < c.length; i++) sum += c[i] / (1.5 + i);
        return Math.log(6) - 6 + Math.log(Math.sqrt(2*Math.PI)*sum/.5);
    }

    private static double[] exactLowerTails(int m, int n) {
        int maxSum = m*(m+2*n+1)/2;
        long[][] ways = new long[m+1][maxSum+1];
        ways[0][0] = 1;
        for (int rank = 1; rank <= m+n; rank++) {
            for (int k = Math.min(m, rank); k > 0; k--)
                for (int s = maxSum; s >= rank; s--) ways[k][s] += ways[k-1][s-rank];
        }
        long total = Arrays.stream(ways[m]).sum();
        int minSum = m*(m+1)/2;
        double[] ps = new double[m*n+1];
        long lower = 0;
        for (int u = 0; u < ps.length; u++) {
            // The authors' survival table copies its U=1 entry into index zero.
            ps[u] = Math.min(1, 2.0*Math.max(1L, lower)/total);
            lower += ways[m][minSum+u];
        }
        return ps;
    }

    private static double kolmogorov(double x) {
        double sum = 0, previous = 0;
        for (int k = 1; k <= 100; k++) {
            double term = Math.exp(-2*x*x*k*k);
            sum += k % 2 == 1 ? term : -term;
            if (term <= .001*previous || term <= 1e-8*sum) return 2*sum;
            previous = term;
        }
        return 1;
    }

    private static final class Counts {
        final int[] tree;
        Counts(int ranks) { tree = new int[ranks + 1]; }
        void add(int rank) {
            for (int i = rank + 1; i < tree.length; i += i & -i) tree[i]++;
        }
        int before(int rank) {
            int n = 0;
            for (int i = rank; i > 0; i -= i & -i) n += tree[i];
            return n;
        }
    }

    private static int lowerBound(double[] sorted, double v) {
        int a = 0, b = sorted.length;
        while (a < b) {
            int mid = a + (b - a)/2;
            if (sorted[mid] < v) a = mid+1; else b = mid;
        }
        return a;
    }

    // For each unique anchor, partition each group's empirical distribution into nine
    // cells along position and fraction. A sweep over positions avoids quadratic rescans.
    private static double quadrantDistance(List<Site> sites, double[][] scores, int[] sizes) {
        double[] ranks = Arrays.copyOf(scores[0], Math.addExact(sizes[0], sizes[1]));
        System.arraycopy(scores[1], 0, ranks, sizes[0], sizes[1]);
        Arrays.sort(ranks);
        int distinct = 0;
        for (double x : ranks)
            if (distinct == 0 || ranks[distinct-1] != x) ranks[distinct++] = x;
        ranks = Arrays.copyOf(ranks, distinct);
        int[][] totals = new int[2][distinct+1];
        Counts[] prior = {new Counts(distinct), new Counts(distinct)};
        for (int g = 0; g < 2; g++) {
            for (double value : scores[g]) totals[g][lowerBound(ranks, value)+1]++;
            for (int i = 0; i < distinct; i++) totals[g][i+1] += totals[g][i];
        }
        int[] seen = new int[2];
        double[] max = new double[2];
        double[][] diff = new double[3][3];
        for (Site site : sites) {
            double[][] local = {site.values[0].clone(), site.values[1].clone()};
            Arrays.sort(local[0]);
            Arrays.sort(local[1]);
            int[] offset = new int[2];
            while (offset[0] < local[0].length || offset[1] < local[1].length) {
                double v = Math.min(next(local[0], offset[0]), next(local[1], offset[1]));
                int rank = lowerBound(ranks, v);
                boolean[] anchor = new boolean[2];
                for (double[] row : diff) Arrays.fill(row, 0);
                for (int g = 0; g < 2; g++) {
                    int lo = offset[g];
                    while (offset[g] < local[g].length && local[g][offset[g]] == v) offset[g]++;
                    int eq = offset[g]-lo;
                    anchor[g] = eq > 0;
                    int earlierLo = prior[g].before(rank);
                    int earlierEq = prior[g].before(rank+1) - earlierLo;
                    int laterLo = totals[g][rank] - earlierLo - lo;
                    int laterEq = totals[g][rank+1] - totals[g][rank] - earlierEq - eq;
                    double weight = (g == 0 ? 1.0 : -1.0)/sizes[g];
                    addCounts(diff[0], seen[g], earlierLo, earlierEq, weight);
                    addCounts(diff[1], local[g].length, lo, eq, weight);
                    addCounts(diff[2], sizes[g]-seen[g]-local[g].length, laterLo, laterEq, weight);
                }
                double d = 0;
                for (int i = 0; i <= 2; i += 2) {
                    for (int j = 0; j <= 2; j += 2) {
                        // Each quadrant independently includes/excludes either shared axis
                        // and the center. Its extrema include all positive or negative bins.
                        double x = diff[1][j], y = diff[i][1], c = diff[1][1], base = diff[i][j];
                        d = Math.max(d, Math.abs(base + Math.min(0,x) + Math.min(0,y) + Math.min(0,c)));
                        d = Math.max(d, Math.abs(base + Math.max(0,x) + Math.max(0,y) + Math.max(0,c)));
                    }
                }
                for (int g = 0; g < 2; g++) if (anchor[g]) max[g] = Math.max(max[g], d);
            }
            for (int g = 0; g < 2; g++) {
                for (double value : local[g]) prior[g].add(lowerBound(ranks, value));
                seen[g] += local[g].length;
            }
        }
        return (max[0]+max[1])/2;
    }

    private static double next(double[] xs, int index) {
        return index == xs.length ? Double.POSITIVE_INFINITY : xs[index];
    }

    private static void addCounts(double[] row, int total, int below, int equal, double weight) {
        row[0] += weight*below;
        row[1] += weight*equal;
        row[2] += weight*(total-below-equal);
    }
}
