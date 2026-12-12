/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import jdistlib.Normal;
import jdistlib.T;

/** Two-sided contrast inference from a reported t or standard normal statistic. */
public final class StatsmodelsInference {
    private StatsmodelsInference() {}
    public enum Reference {
        STUDENT_T, NORMAL
    }

    public static double probability(double statistic, Reference ref, double df) {
        if (Double.isNaN(statistic)) return Double.NaN;
        if (ref == Reference.NORMAL) return 2 * Normal.cumulative(Math.abs(statistic), 0, 1, false, false);
        return df > 0 && Double.isFinite(df) ? 2 * T.cumulative(Math.abs(statistic), df, false, false) : Double.NaN;
    }

    public static double critical95(Reference ref, double df) {
        if (ref == Reference.NORMAL) return Normal.quantile(0.975, 0, 1, true, false);
        return df > 0 && Double.isFinite(df) ? T.quantile(0.975, df, true, false) : Double.NaN;
    }
}
