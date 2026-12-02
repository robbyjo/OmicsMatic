/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import jdistlib.disttest.NormalityTest;

/** Normality tests for one column of observations or supplied model residuals. */
public final class ColumnNormality {
    private ColumnNormality() {}

    public enum Test {
        DAGOSTINO("dagostino", "K2", 8),
        ANDERSON("anderson", "A2", 8),
        SHAPIRO("shapiro", "W", 3),
        LILLIEFORS("lilliefors", "D", 5);

        public final String option;
        public final String statistic;
        public final int minimum;
        Test(String option, String statistic, int minimum) {
            this.option = option;
            this.statistic = statistic;
            this.minimum = minimum;
        }
        public static Test parse(String name) {
            for (Test t : values()) if (t.option.equals(name)) return t;
            throw new IllegalArgumentException("Unknown normality test " + name);
        }
    }

    /** relation and probability express either an estimate or a lower bound. */
    public record Result(double statistic, String relation, double probability) {}

    public static Result evaluate(Test test, double[] sample) {
        double[] x = StatisticsSupport.sample(sample, test.minimum, test.option);
        if (test == Test.SHAPIRO && x.length >= 5000)
            throw new IllegalArgumentException("The Prism Shapiro-Wilk profile requires fewer than 5000 observations");
        boolean variable = false;
        for (double v : x) if (v != x[0]) { variable = true; break; }
        if (!variable) throw new IllegalArgumentException("A constant column has no estimated normal distribution");
        int n = x.length;
        double statistic, p;
        switch (test) {
            case DAGOSTINO -> {
                statistic = NormalityTest.dagostino_pearson_statistic(x);
                p = NormalityTest.dagostino_pearson_pvalue(statistic);
            }
            case ANDERSON -> {
                // The Prism worked tables print raw A²; their probabilities
                // incorporate the finite-sample adjustment inside this call.
                statistic = NormalityTest.anderson_darling_statistic(x);
                p = NormalityTest.anderson_darling_pvalue(statistic, n);
            }
            case SHAPIRO -> {
                StatisticalTestResult w = StatisticalTests.shapiroWilk(x);
                statistic = w.statistic();
                p = w.pValue();
            }
            case LILLIEFORS -> {
                statistic = NormalityTest.kolmogorov_lilliefors_statistic(x);
                // Prism thresholds the Dallal-Wilkinson approximation directly.
                // JDistlib's general-purpose p-value adds a large-P approximation here.
                double m = Math.min(n, 100);
                double d = n > 100 ? statistic * Math.pow(n / 100.0, 0.49) : statistic;
                double logP = -7.01256*d*d*(m+2.78019) + 2.99587*d*Math.sqrt(m+2.78019)
                        - 0.122119 + 0.974598/Math.sqrt(m) + 1.67997/m;
                if (Double.isFinite(statistic) && logP > Math.log(0.1))
                    return new Result(statistic, ">", 0.1);
                p = Math.exp(logP);
            }
            default -> throw new AssertionError(test);
        }
        if (!Double.isFinite(statistic) || !(p >= 0 && p <= 1))
            throw new IllegalArgumentException("Numerical normality result is undefined; inspect the range and precision of this column");
        return new Result(statistic, "=", p);
    }
}
