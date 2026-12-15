/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import java.util.stream.IntStream;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.survival.CoxLikelihoodExistence;
import org.jlinalg.survival.CoxOptions;
import org.jlinalg.survival.CoxRegression;
import org.jlinalg.survival.CoxResult;
import org.jlinalg.survival.CoxSurvivalData;

/** Establish finite likelihood before computing an unpenalized right-censored fit. */
final class RSurvivalCoxFit {
    private static final int SUPPORT_SIZE = 64;

    private RSurvivalCoxFit() { }

    static CoxResult fit(double[] time, boolean[] event, int[] strata, double[][] design,
                         CoxOptions options, Map<String, Object> manifest) {
        var response = CoxSurvivalData.rightCensored(time, event, strata);
        if (time.length > 2 * SUPPORT_SIZE) {
            List<Integer> rows = supportRows(event, design);
            if (rows.size() < time.length && certifiesFinite(time, event, strata, design, rows)) {
                // Deleting subjects only removes event/risk comparisons. A full-rank,
                // positive balance on these true comparisons rules out a recession
                // direction for the whole cohort. The subsequent fit uses every row.
                manifest.put("likelihood_certificate", "finite on an exact subset of risk comparisons");
                manifest.put("certificate_complete_case_rows_zero_based", rows);
                return CoxRegression.fit(response, design, null, options, BackendPolicy.CPU);
            }
        }
        manifest.put("likelihood_certificate", "full risk-set check");
        return CoxRegression.fitChecked(response, design, null, options, BackendPolicy.CPU,
                CoxLikelihoodExistence.Options.defaults()).fit();
    }

    private static List<Integer> supportRows(boolean[] event, double[][] design) {
        int n = event.length;
        int[] events = IntStream.range(0, n).filter(i -> event[i]).toArray();
        var rows = new TreeSet<Integer>();
        for (int k = 0; k < SUPPORT_SIZE; k++) {
            rows.add(spacedIndex(k, n));
            if (events.length > 0) rows.add(events[spacedIndex(k, events.length)]);
        }
        // Include observed extremes to represent infrequent indicators and interactions.
        for (int j = 0; j < design[0].length && events.length > 0; j++) {
            int low = events[0], high = low;
            for (int i : events) {
                if (design[i][j] < design[low][j]) low = i;
                if (design[i][j] > design[high][j]) high = i;
            }
            rows.add(low);
            rows.add(high);
        }
        return List.copyOf(rows);
    }

    private static int spacedIndex(int k, int length) {
        return (int) ((long) k * (length - 1) / (SUPPORT_SIZE - 1));
    }

    private static boolean certifiesFinite(double[] time, boolean[] event, int[] strata,
                                            double[][] design, List<Integer> rows) {
        int n = rows.size();
        double[] selectedTime = new double[n];
        boolean[] selectedEvent = new boolean[n];
        int[] selectedStrata = new int[n];
        double[][] selectedDesign = new double[n][];
        for (int j = 0; j < n; j++) {
            int i = rows.get(j);
            selectedTime[j] = time[i];
            selectedEvent[j] = event[i];
            selectedStrata[j] = strata[i];
            selectedDesign[j] = design[i];
        }
        var response = CoxSurvivalData.rightCensored(selectedTime, selectedEvent, selectedStrata);
        return CoxLikelihoodExistence.analyze(response, selectedDesign).finiteMaximum();
    }
}
