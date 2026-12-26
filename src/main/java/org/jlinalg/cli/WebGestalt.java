/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Weighted, pre-ranked WebGestalt GSEA. See docs/literature/perseus/webgestalt.md. */
final class WebGestalt {
    private WebGestalt() {}

    record Gene(String id, double score) {}
    record Term(String name, int[] members) {}
    record Walk(double es, int peak, String leading) {}
    record Result(double es, double nes, double p, double fdr) {}
    record Scale(double nes, double p, int side, int extreme) {}
    interface Recorder { void record(int[] order) throws IOException; }

    static double[] weights(List<Gene> genes) {
        return genes.stream().mapToDouble(g -> Math.abs(g.score())).toArray();
    }

    // The score falls along each run of misses. Checking both ends of the run
    // preserves the first maximum absolute excursion without a dense scan.
    private static double score(double[] weights, int[] positions, int[] peak) {
        double mass = 0;
        for (int i : positions) mass += weights[i];
        if (!Double.isFinite(mass) || !Double.isFinite(1.0/mass)) {
            if (mass == 0 && peak == null) return 0;
            throw new IllegalArgumentException("Zero or nonfinite hit weight. Check scores and set membership");
        }
        double hit = 1.0 / mass, miss = 1.0 / (weights.length - positions.length);
        double sum = 0, best = 0;
        int where = 0;
        for (int k = 0; k < positions.length; k++) {
            int i = positions[k];
            double gap = (i-k)*miss;
            double before = sum*hit - gap;
            if (Math.abs(before) > Math.abs(best)) { best = before; where = i; }
            sum += weights[i];
            double after = sum*hit - gap;
            if (Math.abs(after) > Math.abs(best)) { best = after; where = i+1; }
        }
        if (peak != null) peak[0] = where;
        return best;
    }

    static Walk observed(List<Gene> genes, double[] weights, Term term) {
        int[] peak = new int[1];
        double es = score(weights,term.members(),peak);
        var leading = new StringJoiner(";");
        for (int i : term.members())
            if (es > 0 ? i+1 <= peak[0] : i+1 >= peak[0]) leading.add(genes.get(i).id());
        return new Walk(es,peak[0],leading.toString());
    }

    // Upstream uses asymmetric offsets for the two means. Zero contributes
    // to both means, but to the positive side only for nominal P.
    static Scale normalize(double es, double[] nulls, Pool pool) {
        int up = 0, down = 0, side = 0, extreme = 0;
        double upper = 0, lower = 0;
        for (double x : nulls) {
            if (x >= 0) { up++; upper += x; }
            if (x <= 0) { down++; lower += x; }
            if ((es >= 0) == (x >= 0)) {
                side++;
                if (Math.abs(x) >= Math.abs(es)) extreme++;
            }
        }
        double pos = up == 0 ? 1e-6 : upper / (up + 1e-6) + 1e-6;
        double neg = down == 0 ? 1e-6 : -lower / (down - 1e-6) + 1e-6;
        for (double x : nulls) {
            if (x >= 0) pool.add(x / pos);
            if (x <= 0) pool.add(x / neg);
        }
        double nes = es >= 0 ? (up == 0 ? 0 : es/pos) : (down == 0 ? 0 : es/neg);
        return new Scale(nes,side == 0 ? 0 : (double)extreme/side,side,extreme);
    }

    static final class Pool {
        private double[] values;
        private int n, split;

        Pool(int size) { values = new double[size]; }

        void add(double x) {
            if (n == values.length) values = Arrays.copyOf(values,n + Math.max(1,n/2));
            values[n++] = x == 0 ? 0 : x;
        }

        void sort() {
            Arrays.sort(values,0,n);
            split = bound(0,false);
        }

        private int bound(double x, boolean inclusive) {
            int lo = 0, hi = n;
            while (lo < hi) {
                int mid = (lo+hi) >>> 1;
                if (values[mid] < x || (inclusive && values[mid] == x)) lo = mid+1;
                else hi = mid;
            }
            return lo;
        }

        double fdr(double nes, Pool observed) {
            // A zero observed NES has different sign rules for the two denominators.
            int trials = nes > 0 ? n-split : split;
            if (trials == 0) return 0;
            int tail = nes > 0 ? n-bound(nes,false) : nes == 0 ? split : bound(nes,true);
            int total = nes >= 0 ? observed.n-observed.split : observed.split;
            int passed = nes >= 0 ? observed.n-observed.bound(nes,false) : observed.bound(nes,true);
            return Math.min(1.0, ((double)tail*total)/((double)trials*passed));
        }
    }

    static Result[] fit(double[] weights, List<Term> sets, Walk[] observed, int repeats, long seed,
                        Recorder recorder, List<String> warnings) throws IOException {
        int count = sets.size(), n = weights.length;
        double[][] permuted = new double[count][repeats];
        var rng = new SplittableRandom(seed);
        int[] order = new int[n], inverse = new int[n];
        int[][] positions = sets.stream().map(t -> new int[t.members().length]).toArray(int[][]::new);
        long zero = 0;
        for (int b = 0; b < repeats; b++) {
            for (int i = 0; i < n; i++) order[i] = i;
            for (int i = n-1; i > 0; i--) {
                int j = rng.nextInt(i+1);
                int x = order[i]; order[i] = order[j]; order[j] = x;
            }
            if (recorder != null) recorder.record(order);
            for (int i = 0; i < n; i++) inverse[order[i]] = i;
            // Membership moves under a shared permutation. Weights stay at their ranks.
            for (int t = 0; t < count; t++) {
                int[] members = sets.get(t).members(), at = positions[t];
                for (int j = 0; j < members.length; j++) at[j] = inverse[members[j]];
                Arrays.sort(at);
                permuted[t][b] = score(weights,at,null);
                if (permuted[t][b] == 0) zero++;
            }
        }
        Pool nulls = new Pool(count*repeats), actual = new Pool(count);
        Scale[] scales = new Scale[count];
        int empty = 0, noTail = 0;
        for (int i = 0; i < count; i++) {
            scales[i] = normalize(observed[i].es(),permuted[i],nulls);
            if (scales[i].side() == 0) empty++;
            else if (scales[i].extreme() == 0) noTail++;
            actual.add(scales[i].nes());
        }
        if (empty > 0) warnings.add("No same-sign null draws for " + empty +
                " sets. Their nominal P is reported as zero by convention. Increase --permutations before interpretation.");
        if (noTail > 0) warnings.add("No equally extreme same-sign draw for " + noTail +
                " sets. A zero empirical P is limited by the permutation count.");
        if (zero > 0) warnings.add(zero + " null draws scored zero. Check the number of zero weights.");
        nulls.sort();
        actual.sort();
        Result[] results = new Result[count];
        for (int i = 0; i < count; i++) {
            Scale s = scales[i];
            results[i] = new Result(observed[i].es(),s.nes(),s.p(),nulls.fdr(s.nes(),actual));
        }
        return results;
    }
}
