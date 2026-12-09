/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Nearest-neighbour ATT matching on a scalar distance without replacement. */
final class MatchItNearest {
    record Result(boolean[] discarded, int[] subclass, double[] weights, List<List<Integer>> matches,
                  Map<Integer,Double> widths, int retainedTreated, int retainedControls) {}

    static Result match(double[][] x, int[] treatment, double[] distance, int ratio, String order,
                        String discard, Map<Integer,Double> calipers, boolean standardize) throws IOException {
        int n = x.length;
        boolean[] excluded = discard(treatment, distance, discard);
        var widths = new LinkedHashMap<Integer,Double>();
        for (var entry : calipers.entrySet()) {
            int j = entry.getKey();
            widths.put(j, entry.getValue() * (standardize ? sd(x, j, excluded) : 1.0));
        }
        Integer[] byScore = new Integer[n];
        List<Integer> focal = new ArrayList<>();
        List<List<Integer>> matches = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            byScore[i] = i;
            if (treatment[i] == 1 && !excluded[i]) focal.add(i);
            matches.add(new ArrayList<>());
        }
        // R's order(distance) is stable. Equal-propensity controls can lie on either side of their focal row.
        Arrays.sort(byScore, Comparator.comparingDouble(i -> distance[i]));
        Comparator<Integer> scoreOrder = Comparator.comparingDouble(i -> distance[i]);
        if (order.equals("largest")) focal.sort(scoreOrder.reversed());
        if (order.equals("smallest")) focal.sort(scoreOrder);
        boolean[] available = new boolean[n];
        int[] left = new int[n], right = new int[n], startLeft = new int[n], startRight = new int[n];
        for (int rank = 0; rank < n; rank++) {
            int i = byScore[rank];
            available[i] = treatment[i] == 0 && !excluded[i];
            startLeft[i] = startRight[i] = rank;
            left[i] = rank - 1;
            right[i] = rank + 1;
        }
        int matched = 0;
        for (int round = 0; round < ratio; round++) {
            int before = matched;
            for (int i : focal) {
                while (left[i] >= 0 && !eligible(i, byScore[left[i]], x, widths, available)) left[i]--;
                while (right[i] < n && !eligible(i, byScore[right[i]], x, widths, available)) right[i]++;
                if (left[i] < 0 && right[i] == n) continue;
                double leftGap = left[i] < 0 ? Double.POSITIVE_INFINITY : Math.abs(distance[i] - distance[byScore[left[i]]]);
                double rightGap = right[i] == n ? Double.POSITIVE_INFINITY : Math.abs(distance[i] - distance[byScore[right[i]]]);
                // The scalar kernel alternates outwards from previous matches and visits the left side first.
                boolean chooseLeft = leftGap < rightGap ||
                        (leftGap == rightGap && startLeft[i] - left[i] <= right[i] - startRight[i]);
                int control;
                if (chooseLeft) {
                    startLeft[i] = left[i];
                    control = byScore[left[i]--];
                } else {
                    startRight[i] = right[i];
                    control = byScore[right[i]++];
                }
                matches.get(i).add(control);
                available[control] = false;
                matched++;
            }
            if (matched == before) break;
        }
        if (matched == 0) throw new IOException("No units matched. Check common support, covariate calipers and the treatment coding.");
        int[] subclass = new int[n];
        double[] weights = new double[n];
        int sets = 0;
        for (int i = 0; i < n; i++) {
            if (matches.get(i).isEmpty()) continue;
            subclass[i] = ++sets;
            weights[i] = 1;
            for (int j : matches.get(i)) subclass[j] = sets;
        }
        for (int i : focal) {
            int size = matches.get(i).size();
            for (int j : matches.get(i)) weights[j] = ((double) matched / sets) / size;
        }
        return new Result(excluded, subclass, weights, matches, widths, sets, matched);
    }

    private static boolean eligible(int i, int j, double[][] x, Map<Integer,Double> widths, boolean[] available) {
        if (!available[j]) return false;
        for (var e : widths.entrySet()) {
            int k = e.getKey();
            if (Math.abs(x[i][k] - x[j][k]) > e.getValue()) return false;
        }
        return true;
    }

    private static boolean[] discard(int[] group, double[] distance, String policy) {
        double[] min = {Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY};
        double[] max = {Double.NEGATIVE_INFINITY, Double.NEGATIVE_INFINITY};
        for (int i = 0; i < distance.length; i++) {
            min[group[i]] = Math.min(min[group[i]], distance[i]);
            max[group[i]] = Math.max(max[group[i]], distance[i]);
        }
        boolean[] result = new boolean[group.length];
        for (int i = 0; i < group.length; i++) {
            int other = 1 - group[i];
            if (policy.equals("both") || (group[i] == 0 && policy.equals("control")) ||
                    (group[i] == 1 && policy.equals("treated"))) {
                result[i] = distance[i] < min[other] || distance[i] > max[other];
            }
        }
        return result;
    }

    private static double sd(double[][] x, int column, boolean[] discarded) throws IOException {
        double mean = 0, ss = 0;
        int count = 0;
        for (int i = 0; i < x.length; i++) {
            if (discarded[i]) continue;
            double diff = x[i][column] - mean;
            mean += diff / ++count;
            ss += diff * (x[i][column] - mean);
        }
        if (count < 2) throw new IOException("Fewer than two units remain to calculate standardized calipers. Check overlap.");
        return Math.sqrt(ss / (count - 1));
    }
}
