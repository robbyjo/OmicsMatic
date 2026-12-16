/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GlmnetNativeTest {
    @TempDir Path temp;

    private static GlmnetInput panel(boolean binary, boolean intercept) {
        int n = 24;
        String[] names = new String[n];
        double[][] x = new double[n][2];
        double[] y = new double[n];
        int[] folds = new int[n];
        for (int i = 0; i < n; i++) {
            names[i] = "sample" + i;
            folds[i] = i / 8 + 1;
            x[i][0] = i % 8 < 4 ? -1 : 1;
            x[i][1] = 17;
            y[i] = binary ? (i % 8 == 0 || i % 8 >= 5 ? 1 : 0) : 10 + 4 * x[i][0];
        }
        return new GlmnetInput(names, new String[]{"x", "constant"}, x, y, folds,
                new double[]{1, 0.1}, binary ? 1 : 0.5, binary ? "binomial" : "gaussian", true, intercept);
    }

    @Test void gaussianUsesGlmnetResponseScaleAndExcludesTheConstant() throws IOException {
        var m = GlmnetNative.train(panel(false, true), 0)[0];
        assertEquals(10, m.intercept(), 1e-10);
        assertEquals((4 - 0.5) / (1 + 0.5 / 4), m.coefficients()[0], 1e-9);
        assertEquals(0, m.coefficients()[1]);
    }

    @Test void binomialLassoHasKnownPenalizedProbability() throws IOException {
        for (boolean intercept : new boolean[]{true, false}) {
            var model = GlmnetNative.train(panel(true, intercept), 0)[1];
            assertEquals(0, model.intercept(), 1e-8);
            assertEquals(Math.log(0.65 / 0.35), model.coefficients()[0], 1e-6);
            assertEquals(0.65, model.predict(new double[]{1,17}, true), 1e-7);
            assertEquals(0, model.coefficients()[1]);
        }
    }

    @Test void groupedStandardErrorWeightsUnequalFoldSizes() throws IOException {
        int[] folds = {1,1,1,2,2,2,3,3,3,3,3,3};
        double[] y = {1,1,1,2,2,2,3,3,3,3,3,3};
        double[] cv = GlmnetNative.cv(y, new double[y.length], folds, new int[]{3,3,6}, false);
        assertEquals(5.75, cv[0], 1e-12);
        double variance = (3 * Math.pow(1-5.75,2) + 3 * Math.pow(4-5.75,2) + 6 * Math.pow(9-5.75,2)) / 12;
        assertEquals(Math.sqrt(variance / 2), cv[1], 1e-12);
    }

    @Test void smallFoldsUseIndividualLossAndBinomialClipping() throws IOException {
        int[] folds = {1,1,2,2,3,3};
        double[] stats = GlmnetNative.cv(new double[]{0,1,0,1,0,1}, new double[6], folds, new int[]{2,2,2}, true);
        double major = -2 * Math.log(1e-5), minor = -2 * Math.log1p(-1e-5);
        assertEquals((major + minor) / 2, stats[0], 1e-12);
        assertEquals((major - minor) / (2 * Math.sqrt(5)), stats[1], 1e-12);
    }

    @Test void writesAllHeldoutPredictionsAndPrefersLargestLambdaOnATie() throws IOException {
        var data = panel(true, true);
        data.lambdas()[0] = 3;
        data.lambdas()[1] = 2;
        GlmnetNative.fit(data, temp);
        var selection = Files.readAllLines(temp.resolve("selection.tsv"));
        assertEquals("lambda.min\t3.0", selection.get(1));
        assertEquals("lambda.1se\t3.0", selection.get(2));
        var output = Files.readAllLines(temp.resolve("predictions.tsv"));
        assertEquals(49, output.size());
        assertEquals("sample0\t1\t3.0\t0.5", output.get(1));
        assertEquals(7, Files.readAllLines(temp.resolve("coefficients.tsv")).size());
    }

    @Test void rejectsAnUnestimableTrainingFoldOrUnpenalizedSeparation() {
        var data = panel(true, true);
        Arrays.fill(data.y(),0);
        data.y()[0] = 1;
        assertThrows(IOException.class, () -> GlmnetNative.train(data, 1));
        for (int i=0; i<data.y().length; i++) data.y()[i] = data.x()[i][0] > 0 ? 1 : 0;
        data.lambdas()[1] = 0;
        assertTrue(assertThrows(IOException.class, () -> GlmnetNative.train(data, 0))
                .getMessage().contains("separation"));
    }
}
