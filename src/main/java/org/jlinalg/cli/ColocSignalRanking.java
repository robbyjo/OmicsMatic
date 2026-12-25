/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

/** Regional posterior decisions and group maxima, independent of the underlying signal model. */
final class ColocSignalRanking {
    private ColocSignalRanking() { }

    record Pair(String group, String comparison, int signal1, int signal2,
                double h0, double h1, double h2, double h3, double h4) {
        Pair {
            if (group == null || group.isBlank() || comparison == null || comparison.isBlank())
                throw new IllegalArgumentException("Supply nonblank group and comparison IDs");
            if (signal1 < 0 || signal2 < 0)
                throw new IllegalArgumentException("Signal indexes must be nonnegative");
            validateProbabilities(new double[]{h0, h1, h2, h3, h4});
        }
    }
    record Decision(String ratio, String conditional, String pass) { }
    private record Key(String comparison, int signal1, int signal2) { }

    static void validateProbabilities(double[] values) {
        if (values == null || values.length == 0)
            throw new IllegalArgumentException("Supply a nonempty posterior distribution");
        for (double value : values) {
            if (!Double.isFinite(value) || value < 0 || value > 1)
                throw new IllegalArgumentException("Each posterior probability must be finite and in [0,1]");
        }
        double mass = Arrays.stream(values).sum();
        if (Math.abs(mass - 1) > 1e-8)
            throw new IllegalArgumentException("Posterior probabilities sum to " + mass + ", expected 1 within 1e-8");
    }

    static Decision decide(Pair pair, double h4Cutoff, double ratioCutoff) {
        return decide(pair, h4Cutoff, ratioCutoff, false);
    }

    static Decision decide(Pair pair, double h4Cutoff, double ratioCutoff, boolean inclusive) {
        if (!Double.isFinite(h4Cutoff) || h4Cutoff < 0 || h4Cutoff > 1)
            throw new IllegalArgumentException("Supply a finite H4 cutoff in [0,1]");
        if (!Double.isFinite(ratioCutoff) || ratioCutoff < 0)
            throw new IllegalArgumentException("Supply a finite nonnegative H4/H3 cutoff");

        double h3 = pair.h3(), h4 = pair.h4();
        // A stored zero can be caused by underflow. Never use infinite odds as positive evidence.
        double ratio = h3 > 0 ? h4 / h3 : Double.NaN;
        boolean available = Double.isFinite(ratio);
        String conditional = h3 + h4 > 0 ? Double.toString(h4 / (h3 + h4)) : "NA";
        String pass;
        if (h4 < h4Cutoff || (!inclusive && h4 == h4Cutoff)) pass = "FAIL";
        else if (ratioCutoff == 0) pass = "PASS";
        else if (!available) pass = "UNRESOLVED";
        else pass = ratio > ratioCutoff ? "PASS" : "FAIL";
        return new Decision(available ? Double.toString(ratio) : "NA", conditional, pass);
    }

    /** Only complete groups can have a definitive maximum. Preserve every exact tie in input order. */
    static List<Pair> maxima(List<Pair> pairs, Set<String> incomplete) {
        var seen = new HashSet<Key>();
        var best = new HashMap<String, Double>();
        for (Pair pair : pairs) {
            var key = new Key(pair.comparison(), pair.signal1(), pair.signal2());
            if (!seen.add(key))
                throw new IllegalArgumentException("Duplicate comparison and signal indexes " + key);
            best.merge(pair.group(), pair.h4(), Math::max);
        }
        return pairs.stream().filter(pair -> !incomplete.contains(pair.group())
                && pair.h4() == best.get(pair.group())).toList();
    }
}
