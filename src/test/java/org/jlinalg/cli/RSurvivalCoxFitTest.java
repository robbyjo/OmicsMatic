/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Random;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.survival.CoxLikelihoodException;
import org.jlinalg.survival.CoxLikelihoodExistence;
import org.jlinalg.survival.CoxOptions;
import org.jlinalg.survival.CoxRegression;
import org.jlinalg.survival.CoxSurvivalData;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class RSurvivalCoxFitTest {
    @Test void exactSupportCertifiesAFullStratifiedFit() {
        int n = 640;
        double[] time = new double[n];
        boolean[] event = new boolean[n];
        int[] stratum = new int[n];
        double[][] x = new double[n][2];
        var random = new Random(2401);
        for (int i = 0; i < n; i++) {
            time[i] = 1 + random.nextInt(15);
            event[i] = random.nextBoolean();
            stratum[i] = i % 3;
            x[i][0] = random.nextInt(2);
            x[i][1] = random.nextGaussian();
        }
        var options = CoxOptions.defaults();
        var report = new LinkedHashMap<String,Object>();
        var fit = RSurvivalCoxFit.fit(time, event, stratum, x, options, report);
        var full = CoxRegression.fit(CoxSurvivalData.rightCensored(time, event, stratum), x,
                null, options, BackendPolicy.CPU);
        assertArrayEquals(full.beta(), fit.beta(), 0);
        assertArrayEquals(full.covariance(), fit.covariance(), 0);
        assertEquals(full.logPartialLikelihood(), fit.logPartialLikelihood(), 0);
        var rows = (List<?>) report.get("certificate_complete_case_rows_zero_based");
        assertNotNull(rows);
        assertTrue(rows.size() < n);
        int k = rows.size();
        double[] t = new double[k];
        boolean[] e = new boolean[k];
        int[] s = new int[k];
        double[][] d = new double[k][];
        for (int j = 0; j < k; j++) {
            int i = (Integer) rows.get(j);
            t[j] = time[i];
            e[j] = event[i];
            s[j] = stratum[i];
            d[j] = x[i];
        }
        assertTrue(CoxLikelihoodExistence.analyze(CoxSurvivalData.rightCensored(t, e, s), d).finiteMaximum());
    }

    @Test void separatedFullDesignStillRequiresTheOriginalDiagnostic() {
        int n = 180;
        double[] time = new double[n];
        boolean[] event = new boolean[n];
        int[] groups = new int[n];
        double[][] x = new double[n][1];
        for (int i = 0; i < n; i++) {
            event[i] = (i % 3 == 0);
            time[i] = event[i] ? 1.0 : 2.0;
            x[i][0] = event[i] ? 1.0 : 0.0;
            groups[i] = i % 2;
        }
        var manifest = new LinkedHashMap<String,Object>();
        var failure = assertThrows(CoxLikelihoodException.class,
                () -> RSurvivalCoxFit.fit(time, event, groups, x, CoxOptions.defaults(), manifest));
        assertTrue(failure.getMessage().contains("MONOTONE") ||
                failure.getMessage().contains("no finite maximum"), failure.getMessage());
        assertEquals("full risk-set check", manifest.get("likelihood_certificate"));
        assertFalse(manifest.containsKey("certificate_complete_case_rows_zero_based"));
    }
}
