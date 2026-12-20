/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import jdistlib.Binomial;

/**
 * Probability scoring from sufficient statistics, Cox et al. 2011, doi:10.1021/pr101065j.
 * Calibration and rank eligibility follow the 2011 supplement doi:10.1021/pr101065j.s002.
 * Independent log-survival calculation. No candidate generation or peak assignment.
 */
final class AndromedaScores {
    private AndromedaScores() {}

    private static final int[] MOD_BONUS = {42, 28, 22, 16, 9, 5, 2};
    private static final String[] INPUT = {"case_id", "n", "k", "neutral_mass", "nonlabel_modifications",
            "missed_cleavages", "consecutive"};

    static double raw(int n, int k, int q) {
        if (k < 0 || n < k || q < 1) throw new IllegalArgumentException("Require 0 <= k <= n and q >= 1");
        if (k == 0) return 0;
        double p = Math.min(0.5, q / 100.0);
        // P(X >= k) via the upper tail at k-1. Avoid both 1-CDF cancellation and probability underflow.
        double logTail = Binomial.cumulative(k - 1, n, p, false, true);
        if (!Double.isFinite(logTail) || logTail > 0) throw new IllegalArgumentException("Invalid binomial tail");
        return -10 * logTail / Math.log(10.0);
    }

    static double adjustment(double neutralMass, int mods, int cuts, boolean consecutive) {
        if (!Double.isFinite(neutralMass) || neutralMass <= 0 || mods < 0 || cuts < 0)
            throw new IllegalArgumentException("Require a positive neutral precursor mass and nonnegative counts");
        double cleavage = switch (cuts) {
            case 0 -> 53.2;
            case 1 -> consecutive ? 42.1 : 31.1;
            case 2 -> 17;
            default -> 0;
        };
        int modification = mods < MOD_BONUS.length ? MOD_BONUS[mods] : 0;
        return 0.024 * (neutralMass - 600) + modification + cleavage - 100;
    }

    static void score(Path input, Path output, Map<String,Long> totals, List<String> warnings) throws IOException {
        long ranks = 0, extreme = 0;
        var seen = new HashSet<String>();
        try (var t = new MaxQuantTable(input);
             var detail = Files.newBufferedWriter(output.resolve("ranks.tsv"));
             var best = Files.newBufferedWriter(output.resolve("best.tsv"))) {
            t.need(INPUT);
            detail.write("case_id\tq\tn\tk\traw_score\tcorrected_score\teligible\tbest_score\n");
            best.write("case_id\tbest_score\tbest_q\tadjustment\n");
            while (t.next()) {
                String id = t.token("case_id");
                t.require(seen.add(id), "Duplicate case_id");
                String[] trials = t.token("n").split(",", -1);
                String[] hits = t.token("k").split(",", -1);
                t.require(trials.length == hits.length, "Supply parallel n,k vectors starting with q=1");
                String flag = t.token("consecutive");
                t.require(flag.equals("true") || flag.equals("false"), "Use true or false for consecutive");
                double adjustment = adjustment(t.number("neutral_mass"), t.id("nonlabel_modifications"),
                        t.id("missed_cleavages"), Boolean.parseBoolean(flag));
                double[] raw = new double[trials.length];
                int qMin = Math.min(2, trials.length);
                double high = 0;
                int winner = 0;
                for (int i = 0; i < trials.length; i++) {
                    int n = t.integer(trials[i], "n");
                    int k = t.integer(hits[i], "k");
                    t.require(k <= n, "Hits exceed trials for q=" + (i + 1));
                    raw[i] = raw(n, k, i + 1);
                    double corrected = raw[i] + adjustment;
                    if (raw[i] > 3076.5) extreme++;
                    if (i + 1 >= qMin && corrected > 0 && corrected >= high) {
                        high = corrected;
                        winner = i + 1;
                    }
                }
                for (int i = 0; i < trials.length; i++) {
                    detail.write(id + "\t" + (i + 1) + "\t" + trials[i] + "\t" + hits[i] + "\t" + raw[i] + "\t"
                            + (raw[i] + adjustment) + "\t" + (i + 1 >= qMin) + "\t" + high + "\n");
                }
                best.write(id + "\t" + high + "\t" + (winner == 0 ? "" : winner) + "\t" + adjustment + "\n");
                ranks += trials.length;
            }
        }
        totals.put("candidates", (long) seen.size());
        totals.put("rank_rows", ranks);
        totals.put("extreme_tails", extreme);
        if (extreme > 0) warnings.add("Extreme tails detected. The 2011 probability sum can lose precision or return "
                + "infinity. Inspect ranks.tsv. The Java scores use log probabilities.");
    }
}
