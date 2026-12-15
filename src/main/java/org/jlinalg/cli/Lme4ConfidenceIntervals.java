/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/** Two-sided fixed-effect intervals for the native single-random-intercept Gaussian model. */
final class Lme4ConfidenceIntervals {
    record Interval(String term, double estimate, double standardError, double df, double lower, double upper) {}

    private Lme4ConfidenceIntervals() {}

    static double level(Map<String, String> options) throws IOException {
        double value = FollowupSupport.finite(options.getOrDefault("conf-level", "0.95"), "confidence level");
        if (!(value > 0 && value < 1)) throw new IOException("--conf-level must be strictly between 0 and 1");
        return value;
    }

    static List<Interval> write(Path out, List<String> terms, int observations, Lme4Native.Fit fit,
                                String method, double level) throws IOException {
        // lme4::df.residual(merMod) subtracts the fixed effects, theta and the residual scale.
        int residualDf = observations - terms.size() - 2;
        var intervals = new ArrayList<Interval>();
        for (int i = 0; i < terms.size(); i++) {
            double df = method.equals("satterthwaite") ? fit.df()[i] : residualDf;
            if (!(df > 0) || !Double.isFinite(df))
                throw new IOException("Undefined " + method + " interval df for " + terms.get(i)
                        + ". Check the retained sample size and the model variance parameters.");
            // Work in the lower tail to retain precision for confidence levels close to one.
            double critical = -jdistlib.T.quantile((1 - level) / 2, df, true, false);
            double estimate = fit.beta()[i];
            double se = fit.standardError()[i];
            double delta = critical * se;
            if (!Double.isFinite(estimate - delta) || !Double.isFinite(estimate + delta))
                throw new IOException("Unrepresentable interval for " + terms.get(i) + ". Check the confidence level and input scale.");
            intervals.add(new Interval(terms.get(i), estimate, se, df, estimate - delta, estimate + delta));
        }
        try (var csv = VariantScoreAnalysis.output(out, "confidence-intervals.tsv",
                "term", "estimate", "std_error", "df", "conf_level", "method", "lower", "upper")) {
            for (Interval x : intervals)
                csv.printRecord(x.term, x.estimate, x.standardError, x.df, level, method, x.lower, x.upper);
        }
        return intervals;
    }
}
