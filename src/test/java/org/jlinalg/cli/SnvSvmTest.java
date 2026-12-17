/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class SnvSvmTest {
    // sklearn 0.24.1 SVC(C=2.3, gamma=.65, probability=True, random_state=17).
    // Probe .25 after fitting groups of five simulated observations in this order:
    // [-2,-1.8,-1.6,-1.4,-1.1], [-.4,-.25,-.05,.12,.45], [.89,1.1,1.45,1.6,2].
    // The binary fit uses only the first two groups. All constants are public
    // fitted arrays except for the two calibration vectors and output probabilities.

    @Test void binaryPublicSign() {
        double[] actual=SnvSvm.predict(
                new double[]{0.03723057301497001, 0.1703968756742545, 0.3058608558164894, 0.7598570161852692,
                        0.8500160902253981},
                new int[]{3, 2},
                new double[]{-0.0791570663834004, -0.09134713344605636, -2.3, 2.3,
                        0.17050419982945678},
                new double[]{0.05064950953009284},
                new double[]{-1.8005769207477382},
                new double[]{-0.01180323638520604});
        assertArrayEquals(new double[]{0.10075255375635148, 0.8992474462436483},actual,1e-14);
    }

    @Test void multiclassUnevenSupportBlocks() {
        double[] actual=SnvSvm.predict(
                new double[]{0.03723057301497001, 0.1703968756742545, 0.3058608558164894, 0.7598570161852692,
                        0.8500160902253981, 0.9890751147908202, 0.9743350896087494, 0.7662552041820999,
                        0.6252366880842725, 0.13661001749738438},
                new int[]{3, 4, 3},
                new double[]{0.0791570663834004, 0.09134713344605636, 2.3, -2.3,
                        -0.17050419982945678, -0.0, -0.0, -0.7308235453237959,
                        -0.0, -0.625038013311302, 0.6122638631218793, 0.0,
                        0.7435976955132186, 0.0, 0.0, 1.0060203030099204,
                        2.3, -2.3, -1.0060203030099204, -0.0},
                new double[]{-0.05064950953009284, -0.04821164949021382, -0.04552685618400576},
                new double[]{-1.8005769207477382, -1.8360894082173704, -1.7448905236478633},
                new double[]{-0.01180323638520604, -0.04696603570075336, 0.027840297419616064});
        assertArrayEquals(new double[]{0.08438552228726287, 0.7300473486889403, 0.18556712902379702},actual,1e-14);
    }

    @Test void extremeCalibrationUsesClippedPairAndStillCouples() {
        // 0.24.1 predict_proba for a binary model with _probB replaced by +1500.
        var actual=SnvSvm.predict(new double[]{.5,.2},new int[]{1,1},new double[]{.3,-.3},
                new double[]{.35},new double[]{-1.1},new double[]{1500});
        assertEquals(3.00000089999998e-14,actual[0],1e-26);
        assertEquals(.9999999999999699,actual[1],1e-15);
    }

    @Test void equalPairProbabilitiesGiveUniformDistribution() {
        int[] counts={1,1,1,1};
        double[] kernels={1,0,.5,1};
        double[] result=SnvSvm.predict(kernels,counts,new double[12],new double[6],
                new double[6],new double[6]);
        assertArrayEquals(new double[]{.25,.25,.25,.25},result);
        assertArrayEquals(new double[]{1,0,.5,1},kernels);
        assertArrayEquals(new int[]{1,1,1,1},counts);
    }

    @ParameterizedTest @ValueSource(ints={0,1,2,3,4,5,6,7,8,9,10,11,12,13})
    void malformedOrNonfiniteInput(int issue) {
        double[] k={.5,.25}, dual={1,-1}, b={.1}, a={-2}, c={.4};
        int[] n={1,1};
        assertThrows(IllegalArgumentException.class,()-> {
            switch (issue) {
                case 0 -> SnvSvm.predict(null,n,dual,b,a,c);
                case 1 -> SnvSvm.predict(k,new int[]{2},dual,b,a,c);
                case 2 -> SnvSvm.predict(k,new int[]{1,0},dual,b,a,c);
                case 3 -> SnvSvm.predict(k,new int[]{Integer.MAX_VALUE,3},dual,b,a,c);
                case 4 -> SnvSvm.predict(k,n,new double[1],b,a,c);
                case 5 -> SnvSvm.predict(k,n,dual,new double[0],a,c);
                case 6 -> SnvSvm.predict(k,n,dual,b,new double[2],c);
                case 7 -> SnvSvm.predict(k,n,dual,b,a,new double[0]);
                case 8 -> SnvSvm.predict(new double[]{Double.NaN,1},n,dual,b,a,c);
                case 9 -> SnvSvm.predict(new double[]{0,-1},n,dual,b,a,c);
                case 10 -> SnvSvm.predict(new double[]{2,1},n,dual,b,a,c);
                case 11 -> SnvSvm.predict(k,n,new double[]{Double.POSITIVE_INFINITY,0},b,a,c);
                case 12 -> SnvSvm.predict(k,n,dual,b,a,new double[]{Double.NaN});
                case 13 -> SnvSvm.predict(new double[]{1,1,1},n,new double[3],b,a,c);
            }
        });
    }
}
