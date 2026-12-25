/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.PlinkLdPanel.MISSING;
import static org.jlinalg.cli.PlinkLdPanel.SCALE;

/**
 * Haplotype-frequency LD inferred from unphased diploid dosages.
 * Statistical convention: PLINK 2 b.1.2, plink2_ld.cc, DosageUnphasedDotprodComponents
 * and PhasedLD. Solve the likelihood equation independently by partitioned bisection.
 */
final class PlinkDosagePhase {
    private PlinkDosagePhase() {}

    static PlinkNativeLd.Pair pair(char[] x, char[] y, boolean flipX, boolean flipY) {
        int n = 0;
        long sx = 0, sy = 0, known = 0, uncertain = 0;
        for (int i = 0; i < x.length; i++) {
            if (x[i] == MISSING || y[i] == MISSING) continue;
            int u = flipX ? 2 * SCALE - x[i] : x[i];
            int v = flipY ? 2 * SCALE - y[i] : y[i];
            // Joint ALT copies are bounded by max(0,u+v-2) and min(u,v).
            // Only the width of this interval requires phase inference.
            int lower = Math.max(0, u + v - 2 * SCALE);
            known += lower;
            uncertain += Math.min(u, v) - lower;
            sx += u;
            sy += v;
            n++;
        }
        if (n == 0) return undefined(n);
        double scale = .5 / n / SCALE;
        double a = Math.max(0, 1 - (sx + sy - known) * scale);
        double b = (sy - known - uncertain) * scale;
        double c = (sx - known - uncertain) * scale;
        double d = known * scale;
        double h = uncertain * scale;
        double p = a + b + h, q = a + c + h;
        if (Math.min(Math.min(p, q), Math.min(1 - p, 1 - q)) < 0x1p-47) return undefined(n);
        double coupled = h == 0 ? 0 : new Likelihood(a, b, c, d, h).maximum();
        double delta = a + coupled - p * q;
        if (Math.abs(delta) < 0x1p-44) delta = 0;
        double r2 = delta * delta / (p * q * ((1 - p) * (1 - q)));
        // Swapping the two rows or columns of the fixed table leaves the
        // likelihood unchanged in these cases. Opposite signs then fit equally
        // well. Compare exact integer counts before any floating point rounding.
        long aa = 2L * SCALE * n - sx - sy + known;
        long bb = sy - known - uncertain, cc = sx - known - uncertain;
        boolean tied = delta != 0 && ((aa == bb && cc == known) || (aa == cc && bb == known));
        return new PlinkNativeLd.Pair(n, Math.copySign(Math.sqrt(r2), tied ? -1 : delta), r2, tied);
    }

    private static PlinkNativeLd.Pair undefined(int n) {
        return new PlinkNativeLd.Pair(n, Double.NaN, Double.NaN);
    }

    // Splitting the uncertain mass at x gives (a+x, b+h-x, c+h-x, d+x).
    private record Likelihood(double a, double b, double c, double d, double h) {
        double equation(double x) {
            double y = h - x;
            return x * (b + y) * (c + y) - y * (a + x) * (d + x);
        }

        double score(double x) {
            double aa = a + x, dd = d + x, bb = b + h - x, cc = c + h - x;
            double joint = bb * cc + aa * dd;
            double value = joint == 0 ? 0 : h * Math.log(joint);
            if (a > 0) value += a * Math.log(aa);
            if (b > 0) value += b * Math.log(bb);
            if (c > 0) value += c * Math.log(cc);
            if (d > 0) value += d * Math.log(dd);
            return value;
        }

        double maximum() {
            if (a * d == 0 && b * c == 0) {
                // Both endpoints are roots. An exact tie goes to the smaller root.
                double best = 0;
                double gap = b + c - (a + d);
                if (Math.abs(gap) + 0x1p-35 < h) {
                    double mid = (h + gap) / 2;
                    if (score(mid) > score(best)) best = mid;
                }
                return score(h) > score(best) ? h : best;
            }
            // The derivative of the cubic is 6x² + 2ux + v. Each interval
            // between successive turning points contains at most one simple
            // root. A maximum must cross from negative to positive or be an
            // endpoint. Scoring all feasible roots avoids a local EM solution.
            double u = a + d - b - c - 3 * h;
            double v = a * d + b * c + h * (b + c - (a + d) + h);
            double disc = Math.fma(u, u, -6 * v);
            double left = 0, right = h;
            if (disc > 0) {
                double t = -u - Math.copySign(Math.sqrt(disc), u);
                left = Math.min(t / 6, v / t);
                right = Math.max(t / 6, v / t);
            }
            double best = Double.NaN;
            double low = 0;
            for (int i = 0; i < 3; i++) {
                double high = i == 0 ? left : i == 1 ? right : h;
                if (high <= low || high > h) continue;
                double start = equation(low), end = equation(high);
                if (start == 0) best = choose(best, low);
                if (start * end < 0) best = choose(best, bisect(low, high, start));
                if (end == 0) best = choose(best, high);
                low = high;
            }
            if (Double.isNaN(best)) throw new ArithmeticException("Cannot resolve dosage LD likelihood");
            return best;
        }

        double choose(double best, double x) {
            // Match PLINK's near-boundary snapping on the physical interval.
            if (x < 0x1p-32) x = 0;
            else if (x > h - 0x1p-32 && (b == 0 || c == 0)) x = h;
            return Double.isNaN(best) || score(x) > score(best) ? x : best;
        }

        double bisect(double lo, double hi, double start) {
            for (int i = 0; i < 80; i++) {
                double x = lo + (hi - lo) * .5;
                if (x == lo || x == hi) break;
                double f = equation(x);
                if (f == 0) return x;
                if ((f < 0) == (start < 0)) lo = x;
                else hi = x;
            }
            return (lo + hi) * .5;
        }
    }
}
