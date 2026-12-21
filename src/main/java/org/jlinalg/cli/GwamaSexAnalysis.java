/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.jlinalg.meta.GwamaMath;
import jdistlib.ChiSquare;

/** Fixed-effect summary analysis. Keep GWAMA's polynomial tails separate from the chi-square test. */
final class GwamaSexAnalysis {
    private GwamaSexAnalysis() {}

    record Effect(double beta, double se, boolean male) {}
    record Fit(int n, Double beta, Double se, double z, double p) {
        static Fit fromZ(double z) {
            return new Fit(0, null, null, z, GwamaWorkflowAudit.legacyTail(square(z)));
        }
    }

    record Tests(Double differentiated, Double heterogeneity, Double q, Double between,
                 boolean opposite, String screen, boolean cancellation) {}

    static Fit fit(List<Effect> effects, Boolean male) {
        int n = 0;
        for (var e : effects) if (male == null || male == e.male) n++;
        if (n == 0) return null;
        double[] b = new double[n], s = new double[n];
        int i = 0;
        for (var e : effects) if (male == null || male == e.male) {
            b[i] = e.beta;
            s[i++] = e.se;
        }
        var r = GwamaMath.fit(b, s, GwamaMath.Model.FIXED_EFFECT, 1);
        return new Fit(n, r.beta(), r.standardError(), r.z(), r.pValue());
    }

    private static double square(double x) {
        if (!Double.isFinite(x * x)) throw new ArithmeticException("Nonfinite test statistic");
        return x * x;
    }

    static Tests tests(Fit all, Fit male, Fit female, String profile, Double nominal) {
        if (male == null || female == null)
            return new Tests(null, null, null, null, false, "INCOMPLETE", false);
        double sum = square(male.z) + square(female.z);
        if (!Double.isFinite(sum)) throw new ArithmeticException("Overflow in sex-differentiated test");
        double diff = Math.exp(-sum / 2);
        double delta = sum - square(all.z);
        double het = GwamaWorkflowAudit.legacyTail(Math.abs(delta));
        // Direct two-stratum Q avoids cancellation when the combined signal is large.
        // Reported Z scores alone do not supply variances for this independent calculation.
        Double q = null, between = null;
        if (male.beta != null && female.beta != null) {
            q = square((male.beta - female.beta) / Math.hypot(male.se, female.se));
            between = ChiSquare.cumulative(q, 1, false, false);
            if (!Double.isFinite(between)) throw new ArithmeticException("Undefined between-sex tail");
        }
        boolean opposite = (male.z < 0 && female.z > 0) || (male.z > 0 && female.z < 0);
        String screen = "NONE";
        if (profile.equals("r035")) {
            boolean meets = Math.min(male.p, female.p) <= 1.3e-8 && diff <= 1.3e-8 && het <= .0125;
            if (!meets) screen = "FAIL";
            else if (!opposite) screen = "PASS";
            else if (nominal == null) screen = "REVIEW_NOMINAL";
            else screen = Math.max(male.p, female.p) < nominal ? "PASS" : "FAIL";
        } else if (profile.equals("p074")) {
            if (between == null) throw new IllegalArgumentException("P074 requires effects with standard errors");
            screen = between < .01 ? "PASS" : "FAIL";
        }
        return new Tests(diff, het, q, between, opposite, screen, delta < 0);
    }
}
