/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Two-population score conventions from Brielin C. Brown's Popcorn (GPL v3),
 * revisions 3c21c41f and 20a29e8c. See docs/popcorn-tools.md.
 */
package org.jlinalg.genetics;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.genetics.PopcornPanel.*;

/** Cross-population LD covariance scores. The two panels must already be on the same build. */
public final class PopcornLdScores {
    private PopcornLdScores() { }

    public enum Model { EFFECT, IMPACT, H2_WEIGHTED_IMPACT }
    public enum Window { KBP, SNP }

    public record Options(Model model, Window window, int radius, double maf, boolean useBias,
                          Integer fromBp, Integer toBp, int storeSnps) {
        public Options {
            Objects.requireNonNull(model);
            Objects.requireNonNull(window);
            if (radius < 1 || storeSnps < 1 || !(maf >= 0 && maf < .5))
                throw new IllegalArgumentException("Choose a positive radius and store_snps and 0 <= MAF < 0.5");
            if ((fromBp == null) != (toBp == null) || fromBp != null && (fromBp < 0 || toBp <= fromBp))
                throw new IllegalArgumentException("Specify both BP endpoints in increasing order or neither");
        }
    }

    public record Score(int chromosome, int bp, String id, String a1, String a2,
                        double af1, double af2, double score1, double score2, double scoreX, int zeroPairs, double signSensitivity) { }

    public record Result(List<Score> scores, int samples1, int samples2, int variants1, int variants2,
                         int shared, int eligible, int reversed, int firstBlock, int missingSites,
                         long pairs, long zeroProducts) {
        public Result { scores = List.copyOf(scores); }
    }

    private record Match(Site a, Site b, double af1, double af2, int sign) { }
    private record Active(int index, Calls x, Calls y) { }

    /** Compute without a triangular LD matrix. Only sites still inside the window retain calls. */
    public static Result compute(Path first, Path second, Path extract, Options options) throws IOException {
        boolean weighted = options.model == Model.H2_WEIGHTED_IMPACT;
        Set<String> keep = null;
        if (extract != null) {
            keep = new HashSet<>();
            try (var in = Files.newBufferedReader(extract)) {
                for (String s; (s = in.readLine()) != null;) keep.add(s.strip());
            }
        }
        try (var a = new PopcornPanel(first, weighted); var b = new PopcornPanel(second, weighted)) {
            check(a.chromosome == b.chromosome, "Different reference chromosomes");
            Map<String,Site> right = new HashMap<>();
            for (Site site : b.sites) right.put(site.id(), site);
            int end1 = a.rangeEnd(options.toBp), end2 = b.rangeEnd(options.toBp);
            int shared = 0, eligible = 0, reversed = 0;
            List<Match> matches = new ArrayList<>();
            for (Site x : a.sites) {
                Site y = right.get(x.id());
                if (y == null) continue;
                shared++;
                check(x.bp() == y.bp(), "Shared marker order or coordinate mismatch for " + x.id());
                if (x.index() >= end1 || y.index() >= end2 || options.fromBp != null && x.bp() <= options.fromBp
                        || keep != null && !keep.contains(x.id()) || Double.isNaN(x.weight()) || Double.isNaN(y.weight())
                        || !snp(x) || !snp(y)) continue;
                double p = a.read(x).frequency(), q = b.read(y).frequency();
                if (!(p > options.maf && p < 1 - options.maf && q > options.maf && q < 1 - options.maf)) continue;
                eligible++;
                int sign = orientation(x, y, p, q);
                if (sign == 0) continue;
                if (sign < 0) reversed++;
                matches.add(new Match(x, y, p, sign < 0 ? 1 - q : q, sign));
            }
            check(matches.size() >= 2, "Need at least two score rows after reference selection and alignment");
            return accumulate(a, b, options, matches, shared, eligible, reversed);
        }
    }

    private static boolean snp(Site x) throws IOException {
        if (x.a1().length() != 1 || x.a2().length() != 1) return false;
        check("ACGTacgt".contains(x.a1()) && "ACGTacgt".contains(x.a2()) && !x.a1().equals(x.a2()),
                "Require distinct resolved SNP alleles for " + x.id());
        return true;
    }

    private static char complement(char base) {
        return "TGCAtgca".charAt("ACGTacgt".indexOf(base));
    }

    private static int orientation(Site x, Site y, double p, double q) {
        char a = x.a1().charAt(0), b = x.a2().charAt(0), c = y.a1().charAt(0), d = y.a2().charAt(0);
        boolean ambiguous = complement(a) == b;
        boolean forward = (a == c && b == d || a == complement(c) && b == complement(d))
                && (!ambiguous || Math.abs(p - q) < .1);
        boolean reverse = (a == d && b == c || a == complement(d) && b == complement(c))
                && (!ambiguous || Math.abs(p - (1 - q)) < .1);
        return forward == reverse ? 0 : forward ? 1 : -1;
    }

    private static double[] weights(List<Match> sites, Model model, boolean first) throws IOException {
        double[] w = new double[sites.size()];
        double total = 0;
        for (int i = 0; i < w.length; i++) {
            Match s = sites.get(i);
            double p = first ? s.af1 : s.af2;
            w[i] = switch (model) {
                case EFFECT -> 2 * p * (1 - p);
                case IMPACT -> 1;
                case H2_WEIGHTED_IMPACT -> first ? s.a.weight() : s.b.weight();
            };
            total += w[i];
        }
        double mean = total / w.length;
        check(Double.isFinite(mean) && mean > 0, "Require a positive finite mean weight in each retained panel");
        for (int i = 0; i < w.length; i++) w[i] /= mean;
        return w;
    }

    private static long coordinate(List<Match> sites, Options o, int i) {
        return o.window == Window.SNP ? i : sites.get(i).a.bp();
    }

    private static double adjust(double value, double denominator, boolean biased) {
        return biased ? value : value - Math.signum(value) * (1 - Math.abs(value)) / denominator;
    }

    private static Result accumulate(PopcornPanel a, PopcornPanel b, Options o, List<Match> sites,
                                     int shared, int eligible, int reversed) throws IOException {
        int m = sites.size();
        double[] w1 = weights(sites, o.model, true), w2 = weights(sites, o.model, false);
        double[] wx = new double[m], s1 = new double[m], s2 = new double[m], sx = new double[m];
        int[] zeroPairs = new int[m];
        double[] sensitivity = new double[m];
        double d1 = a.samples - 2, d2 = b.samples - 2, dx = Math.sqrt(d1 * d2);
        long radius = o.window == Window.SNP ? o.radius : 1000L * o.radius;
        int initial = 1;
        while (initial < m && coordinate(sites, o, initial) - coordinate(sites, o, 0) <= radius) initial++;
        int stride = Math.max(1000, initial), offset = 0, missing = 0;
        long pairs = 0, zeros = 0;
        Deque<Active> active = new ArrayDeque<>();
        for (int j = 0; j < m; j++) {
            if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("Popcorn computation cancelled");
            // Mirror the upstream buffer admission check even though native eviction is exact.
            if (j > initial && (j - initial) % stride == 0 && j - offset > o.storeSnps) offset += stride;
            long lower = coordinate(sites, o, j) - radius;
            while (!active.isEmpty() && coordinate(sites, o, active.getFirst().index) < lower) active.removeFirst();
            check(active.isEmpty() || active.getFirst().index >= offset,
                    "Window extends beyond source buffer at marker " + j + ". Increase store_snps.");
            Match site = sites.get(j);
            Calls x = a.read(site.a), y = b.read(site.b);
            x.requireVariable(site.a.id());
            y.requireVariable(site.b.id());
            double fraction = x.calledFraction * y.calledFraction;
            if (fraction < 1) missing++;
            wx[j] = Math.sqrt(w1[j] * w2[j]);
            for (Active prev : active) {
                int i = prev.index;
                double r1 = x.correlation(prev.x), r2 = y.correlation(prev.y);
                double u = r1 * r1, v = r2 * r2;
                if (!o.useBias) {
                    u -= (1 - u) / d1;
                    v -= (1 - v) / d2;
                }
                // Unit uses called-only SD, then zeroes missing calls. Within-panel SD uses full N.
                double cross = site.sign * sites.get(i).sign * r1 * r2
                        * Math.sqrt(fraction * prev.x.calledFraction * prev.y.calledFraction);
                if (cross == 0) {
                    zeros++;
                    zeroPairs[i]++;
                    zeroPairs[j]++;
                    // A BLAS dot product close to exact zero may have either sign. Report the
                    // maximum total change from assigning a nonzero sign at these pairs.
                    if (!o.useBias) {
                        sensitivity[i] += wx[j] / dx;
                        sensitivity[j] += wx[i] / dx;
                    }
                }
                cross = adjust(cross, dx, o.useBias);
                s1[i] += u * w1[j]; s1[j] += u * w1[i];
                s2[i] += v * w2[j]; s2[j] += v * w2[i];
                sx[i] += cross * wx[j]; sx[j] += cross * wx[i];
                pairs++;
            }
            s1[j] += w1[j];
            s2[j] += w2[j];
            // The first dense cross block uses observed call rates. Subsequent source rows append 1.
            sx[j] += wx[j] * (j < initial ? adjust(fraction, dx, o.useBias) : 1);
            active.addLast(new Active(j, x, y));
        }
        List<Score> scores = new ArrayList<>(m);
        for (int i = 0; i < m; i++) {
            Match t = sites.get(i);
            check(Double.isFinite(s1[i]) && Double.isFinite(s2[i]) && Double.isFinite(sx[i]),
                    "Nonfinite score for " + t.a.id());
            scores.add(new Score(a.chromosome, t.a.bp(), t.a.id(), t.a.a1(), t.a.a2(),
                    t.af1, t.af2, s1[i], s2[i], sx[i], zeroPairs[i], sensitivity[i]));
        }
        return new Result(scores, a.samples, b.samples, a.sites.size(), b.sites.size(),
                shared, eligible, reversed, initial, missing, pairs, zeros);
    }
}
