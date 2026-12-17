/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.RepeatedFactorial.*;

class RepeatedFactorialTest {
    private static final double TOL = 1e-11;

    private static List<Row> design(double[]... subjects) {
        var rows = new ArrayList<Row>();
        for (int i = 0; i < subjects.length; i++)
            for (int j = 0; j < subjects[i].length; j++)
                rows.add(new Row("s"+i, i < 2 ? "first" : "second", "b"+j, subjects[i][j]));
        return rows;
    }

    // Orthogonal profiles u=(1,0,-1) and v=(1,-2,1) have squared lengths 2 and 6.
    // The group profiles are 2u and 2v, subject means are 9,11,12,16 and the
    // within-subject residuals are v,-v,u,-u. The two scatter eigenvalues are 12,4.
    private static List<Row> balanced() {
        return design(new double[]{12,7,8}, new double[]{12,13,8},
                new double[]{15,8,13}, new double[]{17,12,19});
    }

    private static void check(Effect effect, String term, double ss, int df, double error, int errorDf,
                              double f, double p, double epsilon) {
        assertEquals(term, effect.term());
        assertEquals(ss, effect.ss(), TOL);
        assertEquals(df, effect.df());
        assertEquals(error, effect.errorSS(), TOL);
        assertEquals(errorDf, effect.errorDf());
        assertEquals(f, effect.f(), TOL);
        assertEquals(p, effect.p(), TOL);
        assertEquals(epsilon, effect.epsilon(), TOL);
    }

    @Test void balancedEffectsAndSeparateErrorStrata() throws Exception {
        Result result = fit(balanced(), false);
        assertEquals(4, result.subjects());
        assertEquals(3, result.effects().size());
        assertEquals(0.8, result.epsilon(), TOL);
        check(result.effects().get(0), "A", 48, 1, 30, 2, 3.2, 1 - Math.sqrt(8.0 / 13), 1);
        check(result.effects().get(1), "B", 32, 2, 16, 4, 4, 1.0 / 9, 1);
        check(result.effects().get(2), "A:B", 32, 2, 16, 4, 4, 1.0 / 9, 1);
    }

    @Test void correctionUsesFractionalDegreesOnlyForRepeatedEffects() throws Exception {
        Result result = fit(balanced(), true);
        // epsilon = 16^2 / (2 * (12^2 + 4^2)). Upper tail at F=4 is I_(1/3)(1.6,0.8).
        assertEquals(0.8, result.epsilon(), TOL);
        check(result.effects().get(0), "A", 48, 1, 30, 2, 3.2, 0.21553545944726388, 1);
        check(result.effects().get(1), "B", 32, 2, 16, 4, 4, 0.13491441937259463, 0.8);
        check(result.effects().get(2), "A:B", 32, 2, 16, 4, 4, 0.13491441937259463, 0.8);
    }

    @Test void unequalGroupsUseEqualMarginalWeightsAndPooledResiduals() throws Exception {
        // The second group now has profile u+2v. The marginal profile is 1.5u+v
        // with effective sample size 4/(1/2+1/3). Frequency weighting gives SS 62.8.
        var rows = design(new double[]{12,7,8}, new double[]{12,13,8},
                new double[]{16,8,12}, new double[]{18,12,18}, new double[]{17,10,15});
        Result result = fit(rows, true);
        assertEquals(5, result.subjects());
        check(result.effects().get(0), "A", 57.6, 1, 30, 3, 5.76, 0.09587448227183101, 1);
        check(result.effects().get(1), "B", 50.4, 2, 16, 6, 9.45, 0.023832852342824347, 0.8);
        check(result.effects().get(2), "A:B", 31.2, 2, 16, 6, 5.85, 0.05504885270393216, 0.8);
        Collections.reverse(rows);
        assertEquals(result, fit(rows, true));
    }

    @Test void twoLevelsNeedNoCorrectionAndZeroEffectsAreValid() throws Exception {
        Result result = fit(design(new double[]{1,3}, new double[]{4,2},
                new double[]{2,2}, new double[]{3,3}), true);
        assertEquals(1.0, result.epsilon());
        check(result.effects().get(0), "A", 0, 1, 2, 2, 0, 1, 1);
        check(result.effects().get(1), "B", 0, 1, 4, 2, 0, 1, 1);
        check(result.effects().get(2), "A:B", 0, 1, 4, 2, 0, 1, 1);
    }

    @Test void moreLevelsThanSubjectsWithRankOneResidualCovariance() throws Exception {
        Result result = fit(design(new double[]{11,9,10,10,10}, new double[]{11,13,12,12,12},
                new double[]{15,13,14,14,14}, new double[]{17,19,18,18,18}), true);
        assertEquals(0.25, result.epsilon(), TOL);
        check(result.effects().get(1), "B", 0, 4, 8, 8, 0, 1, 0.25);
    }

    @Test void constantOffsetDoesNotChangeTheFit() throws Exception {
        var shifted = balanced().stream()
                .map(r -> new Row(r.subject(),r.a(),r.b(),r.value()+1e12)).toList();
        assertEquals(fit(balanced(),true), fit(shifted,true));
    }

    @Test void missingDuplicateAndReusedSubjectsAreInvalid() {
        var rows = balanced();
        Row last = rows.remove(rows.size()-1);
        assertThrows(IOException.class, () -> fit(rows, true));
        rows.add(rows.get(0));
        assertThrows(IOException.class, () -> fit(rows, false));
        rows.set(rows.size()-1, new Row(last.subject(),"first",last.b(),last.value()));
        assertThrows(IOException.class, () -> fit(rows, false));
    }

    @Test void insufficientGroupsLevelsOrResidualSubjectsAreInvalid() {
        assertThrows(IOException.class, () -> fit(List.of(), false));
        assertThrows(IOException.class, () -> fit(balanced().subList(0,6), false));
        assertThrows(IOException.class, () -> fit(balanced().stream().filter(r -> r.b().equals("b0")).toList(), true));
        assertThrows(IOException.class, () -> fit(balanced().stream()
                .filter(r -> r.subject().equals("s0") || r.subject().equals("s2")).toList(), true));
    }

    @Test void missingLabelsAndNonfiniteValuesAreInvalid() {
        for (Row invalid : List.of(new Row(null,"first","b0",12), new Row("s0"," ","b0",12),
                new Row("s0","first","NA",12), new Row("s0","first","b0",Double.NaN),
                new Row("s0","first","b0",Double.POSITIVE_INFINITY))) {
            var rows = balanced();
            rows.set(0, invalid);
            assertThrows(IOException.class, () -> fit(rows, true));
        }
    }

    @Test void zeroBetweenOrWithinErrorIsInvalid() {
        // Equal subject means within each group, but varying profiles.
        var flatMeans = design(new double[]{1,3}, new double[]{3,1}, new double[]{2,4}, new double[]{4,2});
        assertThrows(IOException.class, () -> fit(flatMeans, true));
        // Equal profiles within each group, but varying subject means.
        var flatProfiles = design(new double[]{1,2,4}, new double[]{2,3,5},
                new double[]{3,4,2}, new double[]{4,5,3});
        assertThrows(IOException.class, () -> fit(flatProfiles, false));
    }
}
