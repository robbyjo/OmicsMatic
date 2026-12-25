/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.List;
import org.jlinalg.cli.QtlEnrichmentFit.Input;
import org.jlinalg.cli.QtlEnrichmentFit.Result;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class QtlEnrichmentFitTest {
    private static void add(List<Input> rows, boolean high, int genes, int positive, int negative) {
        for (int i = 0; i < positive; i++) rows.add(new Input(high, genes, 1));
        for (int i = 0; i < negative; i++) rows.add(new Input(high, genes, 0));
    }

    private static void fractional(List<Input> rows, boolean high, int genes, int positive, int negative) {
        add(rows, high, genes, positive - 1, negative - 1);
        rows.add(new Input(high, genes, 0.25));
        rows.add(new Input(high, genes, 0.75));
    }

    private static Result skipped(String reason, List<Input> rows) {
        Result result = QtlEnrichmentFit.fit(rows);
        assertEquals(reason, result.reason());
        for (double value : new double[]{result.beta(), result.se(), result.odds(),
                result.lower(), result.upper(), result.p()})
            assertTrue(Double.isNaN(value));
        return result;
    }

    @Test void fractionalResponsesEnterTheAdjustedFitButNotCellCounts() {
        var rows = new ArrayList<Input>();
        // Low odds 1/4 and 1/2, high odds 3/4 and 3/2 at genes 2 and 3.
        // The exact MLE has group OR 3 and gene OR 2. The four information
        // weights are 8/5, 10/3, 24/7 and 24/5, giving Var(beta) = 671/2052.
        fractional(rows, false, 2, 2, 8);
        fractional(rows, false, 3, 5, 10);
        fractional(rows, true, 2, 6, 8);
        fractional(rows, true, 3, 12, 8);
        rows.add(new Input(false, 7, Double.NaN));
        Result result = QtlEnrichmentFit.fit(rows);
        assertEquals("success", result.reason());
        assertEquals(34, result.high());
        assertEquals(25, result.low());
        assertEquals(16, result.highPos());
        assertEquals(14, result.highNeg());
        assertEquals(5, result.lowPos());
        assertEquals(16, result.lowNeg());
        assertEquals(525.0 / 59, result.minimum(), 1e-14);
        assertEquals(Math.log(3), result.beta(), 1e-12);
        assertEquals(Math.sqrt(671.0 / 2052), result.se(), 1e-12);
        assertEquals(3, result.odds(), 1e-12);
        assertEquals(0.9780754285936768, result.lower(), 1e-12);
        assertEquals(9.201744299967363, result.upper(), 1e-12);
        assertEquals(0.05470689246932228, result.p(), 1e-12);
    }

    @Test void groupAndExpectedCountBoundariesAndExistingConstant() {
        var rows = new ArrayList<Input>();
        rows.add(new Input(true, 100, Double.NaN));
        skipped("no_data", rows);
        add(rows, false, 3, 4, 6);
        add(rows, true, 3, 6, 3);
        skipped("small_groups_clusters_9_null_10", rows);
        rows.add(new Input(true, 3, 0));
        Result result = QtlEnrichmentFit.fit(rows);
        assertEquals("success", result.reason());
        assertEquals(5, result.minimum());
        assertEquals(2.25, result.odds(), 1e-12);
        assertEquals(Math.sqrt(5.0 / 6), result.se(), 1e-12);
    }

    @Test void lowFrequencyPrecedesEmptyCellAndUsesPythonRounding() {
        var rows = new ArrayList<Input>();
        add(rows, true, 2, 10, 0);
        add(rows, false, 2, 0, 22);
        assertEquals(3.125, skipped("low_expected_freq_3.12", rows).minimum());
        add(rows, true, 2, 12, 0);
        assertEquals(11, skipped("complete_separation", rows).minimum());
    }

    @Test void fractionsCannotRescueEndpointsForScreening() {
        var rows = new ArrayList<Input>();
        for (boolean high : List.of(true, false)) {
            add(rows, high, 3, 4, 5);
            rows.add(new Input(high, 2, 0.9999999999999999));
        }
        assertEquals(4, skipped("low_expected_freq_4.00", rows).minimum());
    }

    @Test void invalidResponsesAreRejectedInsteadOfFiltered() {
        for (double bad : new double[]{Double.NEGATIVE_INFINITY, -0.01, 1.0001, Double.POSITIVE_INFINITY})
            skipped("error_endog must be in the unit interval.", List.of(new Input(true, 2, bad)));
    }

    @Test void singularGeneCountsAndSeparationByGenesSuppressEstimates() {
        var rows = new ArrayList<Input>();
        add(rows, true, 2, 5, 5);
        add(rows, false, 3, 5, 5);
        skipped("error_Singular matrix", rows);
        rows.clear();
        for (boolean high : List.of(true, false)) {
            add(rows, high, 2, 0, 5);
            add(rows, high, 3, 5, 0);
        }
        skipped("no_convergence", rows);
    }
}
