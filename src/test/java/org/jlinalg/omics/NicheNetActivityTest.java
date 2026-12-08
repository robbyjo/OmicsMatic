/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class NicheNetActivityTest {
    @Test void tiedThresholdsProduceSourceTrapezoids() {
        var scores = NicheNetActivity.score(new double[]{.9,.7,.7,.1}, new boolean[]{true,false,true,false});
        assertEquals(.875, scores.auroc(), 1e-14);
        assertEquals(11.0/12, scores.aupr(), 1e-14);
        assertEquals(5.0/12, scores.auprCorrected(), 1e-14);
        assertEquals(.4/Math.sqrt(.36), scores.pearson(), 1e-14);
    }
    @Test void constantPredictionsAndUnbalancedPrevalence() {
        var scores = NicheNetActivity.score(new double[]{0,0,0,0}, new boolean[]{true,false,false,false});
        assertTrue(Double.isNaN(scores.pearson()));
        assertEquals(.5, scores.auroc());
        assertEquals(.625, scores.aupr());
        assertEquals(.375, scores.auprCorrected());
    }
    @Test void invalidUniverseDoesNotProduceScores() {
        assertThrows(IllegalArgumentException.class, () -> NicheNetActivity.score(new double[]{0,1,2},new boolean[]{true,true,true}));
        assertThrows(IllegalArgumentException.class, () -> NicheNetActivity.score(new double[]{0,1},new boolean[]{false,true}));
        assertThrows(IllegalArgumentException.class, () -> NicheNetActivity.score(new double[]{0,1,Double.NaN},new boolean[]{false,true,false}));
    }
}
