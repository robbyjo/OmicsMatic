/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.Normal;

/** Equation 5 of Cerezo-Wallis et al. (2025), in the order tau, m, ti, sigma. */
final class MatlabNonlinearPulse {
    private MatlabNonlinearPulse() {}

    static double value(double[] b, double t) {
        if (t == 0) return 0;
        return Math.exp(Math.log(2) + Math.log(b[1]) - t/b[0] + logMass(b,t));
    }

    private static double logMass(double[] b, double t) {
        double hi = b[3]/b[0] + b[2]/b[3], lo = hi - t/b[3];
        // Survival tails avoid subtracting CDFs near one on the positive side.
        boolean lower = lo <= 0;
        double a = Normal.cumulative(lower ? hi : lo,0,1,lower,true);
        double c = Normal.cumulative(lower ? lo : hi,0,1,lower,true);
        if (c == Double.NEGATIVE_INFINITY) return a;
        return a + Math.log(-Math.expm1(c-a));
    }

    private static boolean rising(double[] b, double t) {
        double z = b[3]/b[0] + (b[2]-t)/b[3];
        double logSlopeRatio = -0.5*z*z - 0.5*Math.log(2*Math.PI)
                + Math.log(b[0]) - Math.log(b[3]) - logMass(b,t);
        return logSlopeRatio > 0;
    }

    static double[] landmarks(double[] b, double last) {
        double lo = 0, hi = Math.max(1, Math.max(last,b[2]+b[3]));
        for (int i = 0; i < 128 && rising(b,hi); i++) hi *= 2;
        for (int i = 0; i < 100; i++) {
            double mid = lo + (hi-lo)*0.5;
            if (rising(b,mid)) lo = mid; else hi = mid;
        }
        double peak = hi, height = value(b,peak);
        if (!(peak > 0 && height > 0 && Double.isFinite(height))) return null;
        lo = peak; hi = peak + Math.max(1, Math.max(b[0],b[3]));
        for (int i = 0; i < 128 && value(b,hi) > height/2; i++) hi = peak + 2*(hi-peak);
        if (!(value(b,hi) <= height/2)) return null;
        for (int i = 0; i < 100; i++) {
            double mid = lo + (hi-lo)*0.5;
            if (value(b,mid) > height/2) lo = mid; else hi = mid;
        }
        return new double[]{peak,height,hi,hi-peak};
    }
}
