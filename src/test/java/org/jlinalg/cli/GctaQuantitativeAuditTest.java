/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Map;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class GctaQuantitativeAuditTest {
    private static final Map<String,Object> MLM = Map.of("model","FASTGWA_MLM","seed",2026);
    private static final Map<String,Object> LR = Map.of("model","FASTGWA_LINEAR");
    private static final String LINEAR = "Performing fastGWA linear regression analysis...";
    private static final String MIXED = "Performing fastGWA mixed model association analysis...";
    private static final String COHORT = "After matching all the files, 512 individuals to be included in the analysis.\n";
    private static final String MODEL = COHORT + """
            fastGWA-REML converged.
            Vg\t3.18007\t0.696996
            Ve\t2.86569\t0.525715
            Vp\t6.04575
            Heritability = 0.526 (Pval = 5.05401e-06)
            Seed used: 2026
            Mean GRAMMAR-Gamma value = 0.142330
            """ + MIXED + "\n";

    @Test void recordsVarianceAndCalibration() throws Exception {
        var fit = GctaQuantitative.fitted(MODEL.replace("\n","\r\n"), MLM, 512);
        assertEquals(0.526, fit.get("heritability"));
        assertEquals(0.142330, fit.get("gamma"));
        assertEquals(false, fit.get("review_variance"));
        var edge = GctaQuantitative.fitted(MODEL.replace("2.86569","-0.3").replace("0.526","1.05"), MLM, 512);
        assertEquals(-0.3, edge.get("Ve"));
        assertEquals(1.05, edge.get("heritability"));
        assertEquals(true, edge.get("review_variance"));
    }

    @Test void refusesSilentFallbackAndWrongModel() throws Exception {
        assertEquals(Map.of("model","FASTGWA_LINEAR","samples",512), GctaQuantitative.fitted(COHORT + LINEAR, LR, 512));
        String switched = MODEL.replace(MIXED, "In this case, the program will use linear regression for association test.\n" + LINEAR);
        var e = assertThrows(IOException.class, () -> GctaQuantitative.fitted(switched, MLM, 512));
        assertTrue(e.getMessage().contains("linear regression"));
        assertThrows(IOException.class, () -> GctaQuantitative.fitted(MODEL, LR, 512));
        assertThrows(IOException.class, () -> GctaQuantitative.fitted(MODEL + LINEAR, MLM, 512));
        assertThrows(IOException.class, () -> GctaQuantitative.fitted(COHORT + LINEAR, LR, 511));
    }

    @Test void requiresFittedCohortConvergenceSeedAndFiniteEstimates() {
        for (String wrong : new String[]{MODEL.replace("512","511"), MODEL.replace("2026","2025"),
                MODEL.replace("converged","failed"), MODEL.replace("0.142330","0"), MODEL.replace("0.142330","NaN"),
                MODEL.replace("0.525715","-0.2"), MODEL.replace("5.05401e-06","1.01"), MODEL.replace("6.04575","0"),
                MODEL + "Vp 1\n", MODEL + COHORT})
            assertThrows(IOException.class, () -> GctaQuantitative.fitted(wrong, MLM, 512));
    }

    @Test void decodesBedIncludingPaddingAndMissingCalls() throws Exception {
        // A1/A1, missing, heterozygote, A2/A2, A1/A1. Ignore final six bits.
        byte[] bed = {(byte)0xe4, (byte)0xfc};
        GctaQuantitative.checkCalls(bed,5,"s",4,0.625,0.01);
        assertThrows(IOException.class, () -> GctaQuantitative.checkCalls(bed,5,"s",5,0.625,0.01));
        assertThrows(IOException.class, () -> GctaQuantitative.checkCalls(bed,5,"s",4,0.375,0.01));
        assertThrows(IOException.class, () -> GctaQuantitative.checkCalls(bed,5,"s",4,0.625,0.4));
    }
}
