/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.*;
import java.util.*;

/** Compare reported running D/T values without inventing an order within a rounded score. */
final class ProteinScoreTies {
    private ProteinScoreTies() {}

    record Observation(boolean reverse, BigDecimal reported) {}
    enum Match { EXACT, WITHIN_TIE, MISMATCH, UNRESOLVED, NO_Q }
    static final int MAX_MIXED = 18;

    static BigDecimal ratio(long d, long t, MathContext precision) {
        return t == 0 ? null : BigDecimal.valueOf(d).divide(BigDecimal.valueOf(t), precision);
    }

    static boolean matches(BigDecimal value, BigDecimal expected) {
        return value != null && expected != null && value.compareTo(expected) == 0;
    }

    static Match check(List<Observation> rows, long previousD, long previousT, MathContext precision) {
        if (rows.isEmpty()) throw new IllegalArgumentException("Empty score block");
        if (rows.get(0).reported() == null) return Match.NO_Q;
        int d = 0;
        for (var r : rows) if (r.reverse()) d++;
        int n = rows.size();
        BigDecimal end = ratio(previousD + d, previousT + n - d, precision);
        if (end == null) return Match.UNRESOLVED;
        if (n == 1) return matches(rows.get(0).reported(), end) ? Match.EXACT : Match.MISMATCH;

        if (d == 0 || d == n) {
            // The path is fixed. Only the assignment of rows to ranks is unknown.
            var values = rows.stream().map(Observation::reported).sorted().toList();
            for (int i = 1; i <= n; i++) {
                var expected = d == 0 ? ratio(previousD, previousT + i, precision)
                                      : ratio(previousD + i, previousT, precision);
                if (!matches(values.get(d == 0 ? n - i : i - 1), expected)) return Match.MISMATCH;
            }
        } else {
            if (n > MAX_MIXED) return Match.UNRESOLVED;
            if (!feasible(rows, previousD, previousT, precision)) return Match.MISMATCH;
        }
        return rows.stream().allMatch(r -> matches(r.reported(), end)) ? Match.EXACT : Match.WITHIN_TIE;
    }

    // All paths to the same subset of rows have identical cumulative counts.
    // Cache reachability instead of enumerating permutations.
    private static boolean feasible(List<Observation> rows, long d0, long t0, MathContext precision) {
        int n = rows.size(), reverse = 0;
        for (int i = 0; i < n; i++) if (rows.get(i).reverse()) reverse |= 1 << i;
        boolean[] reached = new boolean[1 << n];
        reached[0] = true;
        for (int mask = 0; mask < reached.length - 1; mask++) {
            if (!reached[mask]) continue;
            long d = d0 + Integer.bitCount(mask & reverse);
            long t = t0 + Integer.bitCount(mask & ~reverse);
            BigDecimal target = ratio(d, t + 1, precision), decoy = ratio(d + 1, t, precision);
            for (int i = 0; i < n; i++) {
                int bit = 1 << i;
                if ((mask & bit) != 0 || reached[mask | bit]) continue;
                var row = rows.get(i);
                if (matches(row.reported(), row.reverse() ? decoy : target)) reached[mask | bit] = true;
            }
        }
        return reached[reached.length - 1];
    }
}
