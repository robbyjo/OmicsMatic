/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import java.util.stream.IntStream;

/** Literature-specific count grids and discrete decision rules. No interpolation. */
enum PeerGridRules {
    P019, P104, P183, P203, P212, P219, MAX;

    record Choice(Integer count, String reason, List<Integer> candidates) {}

    static PeerGridRules parse(String value) throws IOException {
        try { return valueOf(value.toUpperCase(Locale.ROOT)); }
        catch (IllegalArgumentException ex) {
            throw new IOException("Choose profile p019, p104, p183, p203, p212, p219 or max");
        }
    }

    static int integer(String s) throws IOException {
        try {
            int n = Integer.parseInt(s);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Use nonnegative integer counts up to 2147483647");
    }

    static int sampleRule(int n) throws IOException {
        if (n == 0) throw new IOException("Provide a positive sample count for P183");
        return n < 150 ? 15 : n < 250 ? 30 : n < 350 ? 45 : 60;
    }

    int[] grid(String supplied) throws IOException {
        int[] known = switch (this) {
            case P104 -> IntStream.iterate(10, k -> k<=98, k -> k+4).toArray();
            case P203 -> IntStream.iterate(5, k -> k<=50, k -> k+5).toArray();
            case P212 -> IntStream.rangeClosed(0,10).map(i -> 10*i).toArray();
            default -> null;
        };
        if (supplied == null && known != null) return known;
        if (supplied == null) throw new IOException("Specify the tested factor counts with --grid in increasing order");
        String[] parts = supplied.split(",",-1);
        int[] grid = new int[parts.length];
        for (int j = 0; j < parts.length; j++) {
            grid[j] = integer(parts[j]);
            if (j > 0 && grid[j] <= grid[j-1]) throw new IOException("Use strictly increasing factor counts");
        }
        if (grid.length < 2) throw new IOException("Provide at least two factor counts");
        if (known != null && !Arrays.equals(known,grid))
            throw new IOException("Restore the complete published factor grid for " + this);
        if (this == P019 && (grid[0]!=5 || grid[grid.length-1]!=50))
            throw new IOException("P019 requires the tested grid from 5 to 50");
        if (this == P219 && ((grid.length!=7 && !Arrays.equals(grid,new int[]{0,1,2,3,4,5,10,15,20,25,30,35,40,45,50})) || grid[grid.length-1]>50 || Arrays.binarySearch(grid,30)<0))
            throw new IOException("Supply seven P219 settings including 30 (maximum 50), or the full Figure S4 grid");
        return grid;
    }

    Choice choose(int[] grid, int[] yields) {
        long max = Arrays.stream(yields).max().orElseThrow();
        if (max == 0) return new Choice(null,"NO_DISCOVERIES",List.of());
        List<Integer> candidates = new ArrayList<>();
        if (this == P212) {
            // Exact strict comparison, including declines. No relative increase is defined from zero.
            for (int i = 1; i < grid.length; i++)
                if (yields[i-1] != 0 && 100L*yields[i] < 101L*yields[i-1]) candidates.add(grid[i-1]);
            if (candidates.isEmpty()) return new Choice(null,"NO_PLATEAU",candidates);
            return new Choice(candidates.get(0),"BEFORE_FIRST_GAIN_LT_1_PERCENT",candidates);
        }
        long best = Long.MAX_VALUE;
        for (int i = 0; i < grid.length; i++) {
            long distance = this == P019 ? Math.abs(20L*yields[i] - 19L*max) : max-yields[i];
            if (distance < best) {
                candidates.clear();
                best = distance;
            }
            if (distance == best) candidates.add(grid[i]);
        }
        // P219 reports a judgment about overfitting, without specifying a mechanical decision rule.
        if (this == P219) return new Choice(null,"REVIEW_OVERFITTING",candidates);
        if (this == P019 && candidates.size() != 1)
            return new Choice(null,"TIED",candidates);
        return new Choice(candidates.get(0),switch (this) {
            case P019 -> "CLOSEST_TO_95_PERCENT";
            case P104 -> candidates.size() == 1 ? "MAXIMUM" : "MINIMUM_AT_MAXIMUM_FIG_S23";
            default -> "MINIMUM_AT_MAXIMUM";
        },candidates);
    }
}
