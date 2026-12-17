/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Random;
import java.util.stream.IntStream;

/** Plan numerical model validation before invoking the fitter. */
final class ForestResampling {
    private ForestResampling() {}

    /** Row and predictor positions are one-based. Training rows are the complement of test. */
    record Split(int run, int seed, List<Integer> test, List<Integer> predictors) {
        Split {
            test = List.copyOf(test);
            predictors = List.copyOf(predictors);
        }
    }

    /**
     * Run 0 fits all rows. Subsequent runs are in repeat-major order. Independent
     * Random streams keep row assignments and fitter seeds stable across changes
     * in the number of sampled predictors. No part of the plan relies on R's RNG.
     */
    static List<Split> plan(List<String> responses, boolean classification, int features, int selected,
                            String validation, int folds, int repeats, double trainFraction, int seed)
            throws IOException {
        if (responses == null || responses.size() < 2) throw new IOException("Supply at least two training rows");
        if (selected < 1 || selected > features)
            throw new IOException("Select between one and the total number of predictors");
        if (!"none".equals(validation) && !"cv".equals(validation) && !"holdout".equals(validation)
                && !"ordered".equals(validation))
            throw new IOException("Choose validation none, cv, ordered or holdout");
        boolean cv = validation.equals("cv");
        boolean holdout = validation.equals("holdout");
        boolean ordered = validation.equals("ordered");
        if (ordered && repeats != 1) throw new IOException("Ordered folds require exactly one repeat");
        if ((cv || ordered) && (folds < 2 || folds > responses.size()))
            throw new IOException("Choose at least two folds and at most one fold per row");
        if (holdout && !(trainFraction > 0 && trainFraction < 1))
            throw new IOException("Choose a finite training fraction strictly between zero and one");
        if ((cv || holdout) && (repeats < 1 || (long) repeats * (cv ? folds : 1) >= Integer.MAX_VALUE))
            throw new IOException("Choose a positive repeat count and fewer total validation runs");

        int n = responses.size();
        double[] y = classification ? null : new double[n];
        var strata = new LinkedHashMap<String, List<Integer>>();
        for (int i = 0; i < n; i++) {
            String value = responses.get(i);
            if (value == null || value.isBlank()) throw new IOException("Missing response at row " + (i + 1));
            if (!classification) {
                try {
                    y[i] = Double.parseDouble(value);
                } catch (NumberFormatException e) {
                    throw new IOException("Invalid numerical response at row " + (i + 1), e);
                }
                if (!Double.isFinite(y[i])) throw new IOException("Nonfinite response at row " + (i + 1));
            }
            strata.computeIfAbsent(classification ? value : "", k -> new ArrayList<>()).add(i + 1);
        }
        if (classification && strata.size() < 2)
            throw new IOException("Supply at least two distinct classes");
        if (cv && strata.values().stream().anyMatch(s -> s.size() < folds))
            throw new IOException("Reduce the fold count. Each class must have at least one row per fold");

        Random root = new Random(seed);
        Random rows = new Random(root.nextLong());
        Random columns = new Random(root.nextLong());
        Random fitter = new Random(root.nextLong());
        List<Integer> all = features == selected ? IntStream.rangeClosed(1, features).boxed().toList() : null;
        List<Split> plan = new ArrayList<>();
        add(plan, n, y, List.of(), features, selected, all, columns, fitter);
        if (ordered) {
            // Right-closed equal-width bins on positions 1..n. Match R cut(seq_len(n), folds).
            List<List<Integer>> tests = new ArrayList<>();
            for (int f = 0; f < folds; f++) tests.add(new ArrayList<>());
            for (List<Integer> stratum : strata.values()) {
                int first = orderedFold(stratum.get(0), n, folds);
                int last = orderedFold(stratum.get(stratum.size() - 1), n, folds);
                if (classification && first == last)
                    throw new IOException("Ordered validation leaves a training fold without a class. Check row order");
                for (int row : stratum) tests.get(orderedFold(row, n, folds)).add(row);
            }
            for (List<Integer> test : tests) {
                Collections.sort(test);
                add(plan, n, y, test, features, selected, all, columns, fitter);
            }
        } else if (cv || holdout) {
            for (int repeat = 0; repeat < repeats; repeat++) {
                List<List<Integer>> tests = new ArrayList<>();
                for (int f = 0; f < (cv ? folds : 1); f++) tests.add(new ArrayList<>());
                int next = 0;
                for (List<Integer> stratum : strata.values()) {
                    List<Integer> shuffled = new ArrayList<>(stratum);
                    Collections.shuffle(shuffled, rows);
                    if (cv) {
                        // Carry the offset across strata to balance whole-fold sizes too.
                        for (int row : shuffled) {
                            tests.get(next).add(row);
                            next = (next + 1) % folds;
                        }
                    } else {
                        // Decimal multiplication avoids losing a row at e.g. 0.58 times 100.
                        int train = BigDecimal.valueOf(trainFraction).multiply(BigDecimal.valueOf(stratum.size()))
                                .intValue();
                        if (train == 0 || train == stratum.size())
                            throw new IOException("Adjust the training fraction so each group has training and test rows");
                        tests.get(0).addAll(shuffled.subList(train, shuffled.size()));
                    }
                }
                for (List<Integer> test : tests) {
                    Collections.sort(test);
                    add(plan, n, y, test, features, selected, all, columns, fitter);
                }
            }
        }
        return List.copyOf(plan);
    }

    private static int orderedFold(int row, int n, int folds) {
        // max(1, ceil((row - 1) * folds / (n - 1))), converted to zero-based indexes.
        return row == 1 ? 0 : (int) (((long) (row - 1) * folds - 1) / (n - 1));
    }

    private static void add(List<Split> plan, int n, double[] y, List<Integer> test, int features,
                            int selected, List<Integer> all, Random columns, Random fitter) throws IOException {
        int run = plan.size();
        if (n - test.size() < 2)
            throw new IOException("At least two training rows are required in run " + run);
        if (y != null && !varies(y, test))
            throw new IOException("Regression response is constant in the training rows of run " + run);
        // Floyd's algorithm samples without replacement using O(selected) space.
        List<Integer> predictors = all;
        if (predictors == null) {
            var sample = new HashSet<Integer>();
            for (int j = features - selected; j < features; j++) {
                int draw = columns.nextInt(j + 1) + 1;
                if (!sample.add(draw)) sample.add(j + 1);
            }
            predictors = sample.stream().sorted().toList();
        }
        plan.add(new Split(run, fitter.nextInt(Integer.MAX_VALUE) + 1, test, predictors));
    }

    private static boolean varies(double[] y, List<Integer> test) {
        double first = Double.NaN;
        int cursor = 0;
        for (int i = 0; i < y.length; i++) {
            if (cursor < test.size() && test.get(cursor) == i + 1) {
                cursor++;
            } else if (Double.isNaN(first)) {
                first = y[i];
            } else if (first != y[i]) {
                return true;
            }
        }
        return false;
    }
}
