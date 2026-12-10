/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MvmapitUnivariateCliTest {
    @TempDir Path dir;
    private static final double[][] X = {
        {0,0,0,1,1,1,2,2,1,2,0,1}, {0,2,0,2,0,2,0,1,0,2,2,0},
        {2,1,1,2,1,0,2,0,1,2,0,1}, {0,1,2,0,2,1,0,2,0,0,1,2},
        {0,2,1,0,1,0,2,1,0,2,1,0}, {1,1,0,0,2,0,0,0,1,2,1,2}
    };
    private static final double[] Y = {1.3,-.8,-1,.7,.9,1.4,-.4,2.2,-1.1,1.8,.3,-.7};
    private static final double[] C = {0,1,0,1,1,0,1,1,0,0,0,1};

    private static MvMapitMoments model(double[][] x, double[] y, double[]... covs) {
        var covNames = IntStream.range(0, covs.length).mapToObj(i -> "Z" + i).toList();
        var data = new MvMapitData(List.of(), List.of(), x, y, covs, covNames, new boolean[x.length]);
        return new MvMapitMoments(data, true);
    }

    @Test void signedMomentsAndInferenceMatchIndependentRAndMvmapit203() {
        var model = model(X, Y);
        var first = model.fit(0, "normal", .05, 1e-8);
        assertEquals(.14324311828318, first.interaction(), 1e-12);
        assertEquals(-.41107700317556, first.background(), 1e-12);
        assertEquals(1.54094551401241, first.residual(), 1e-12);
        assertEquals(.1125141857216322, first.pve(), 1e-12);
        assertEquals(.1727534106025333, first.variance(), 1e-12);
        double[] normal = {.7303681509883111,.2776886924572359,.5546149891376666,
                           .7936539694937542,.792488470948159,.6692736604394155};
        double[] davies = {.5237040385303071,.3525924982916231,.3585483062428132,
                           .6516705636290068,.6772713123393119,.3686021410224876};
        for (int i = 0; i < X.length; i++) {
            assertEquals(normal[i], model.fit(i, "normal", .6, 1e-8).p(), 1e-12);
            assertEquals(davies[i], model.fit(i, "davies", .6, 1e-8).p(), 2e-8);
            var hybrid = model.fit(i, "hybrid", .6, 1e-8);
            assertEquals(normal[i] <= .6 ? "davies" : "normal", hybrid.method());
            assertEquals(normal[i] <= .6 ? davies[i] : normal[i], hybrid.p(), 2e-8);
        }
        assertEquals("davies", model.fit(0, "hybrid", first.p(), 1e-8).method());
    }

    @Test void covariateProjectionAndAlleleReversalPreserveReportedReferenceTest() {
        var fit = model(X, Y, C).fit(0, "davies", .05, 1e-8);
        assertEquals(.2180842286059158, fit.pve(), 1e-12);
        assertEquals(.6877174039987104, fit.normalP(), 1e-12);
        assertEquals(.3515140340350209, fit.p(), 2e-8);
        double[][] reversed = X.clone();
        reversed[0] = Arrays.stream(X[0]).map(v -> 2-v).toArray();
        var flipped = model(reversed, Y, C).fit(0, "davies", .05, 1e-8);
        assertEquals(fit.p(), flipped.p(), 2e-8);
        assertEquals(fit.pve(), flipped.pve(), 1e-12);
    }

    @Test void jacobiRetryPreservesSignedSpectrumAndEigenvectorOrientation() {
        double[][] input = {{1,3,0},{3,1,0},{0,0,4}};
        var spectrum = MvMapitMixture.jacobiSpectrum(input, true);
        assertArrayEquals(new double[]{4,4,-2}, spectrum.values(), 1e-12);
        assertTrue(spectrum.jacobiUsed());
        for (int i = 0; i < input.length; i++) for (int j = 0; j < input.length; j++) {
            double value = 0;
            for (int k = 0; k < input.length; k++)
                value += spectrum.vectors().getEntry(i,k) * spectrum.values()[k] * spectrum.vectors().getEntry(j,k);
            assertEquals(input[i][j], value, 1e-12);
        }
        assertArrayEquals(spectrum.values(), MvMapitMixture.jacobiSpectrum(input, false).values(), 1e-12);
    }

    @Test void undefinedMomentsAndSingularitiesArePreserved() {
        var bad = model(X, new double[]{-4,1,3,-1,2,4,-3,2,-4,-3,3,1})
                .fit(0, "hybrid", .05, 1e-8);
        assertTrue(bad.variance() < 0);
        assertTrue(Double.isNaN(bad.p()));
        assertEquals("NEGATIVE_NORMAL_VARIANCE", bad.status());
        var aliased = model(X, Y, X[0]).fit(0, "normal", .05, 1e-8);
        assertEquals("FOCAL_COLLINEAR_WITH_COVARIATES", aliased.status());
        assertEquals("SINGULAR_KERNEL_MOMENTS",
                model(new double[][]{X[0],X[0],X[0]},Y).fit(0,"normal",.05,1e-8).status());
        double[] constant = new double[Y.length];
        Arrays.fill(constant, 40.0);
        var error = assertThrows(IllegalArgumentException.class, () -> model(X, constant));
        assertTrue(error.getMessage().contains("varying phenotype"));
    }

    @Test void orderedIdSelectionRetainsBackgroundAndReportsSelectedConstant() throws Exception {
        var ids = IntStream.range(0,Y.length).mapToObj(i -> "s" + i).toList();
        var genotypes = new ArrayList<String>();
        genotypes.add("variant\t" + String.join("\t", ids));
        for (int i = 0; i <= X.length; i++) {
            var row = new StringBuilder("v" + i);
            for (double v : i == X.length ? new double[Y.length] : X[i]) row.append('\t').append(v);
            genotypes.add(row.toString());
        }
        var phenotypes = new ArrayList<String>();
        phenotypes.add("sample\tscore");
        for (int i = Y.length - 1; i >= 0; i--) phenotypes.add(ids.get(i) + "\t" + Y[i]);
        Path x = Files.write(dir.resolve("x.tsv"), genotypes);
        Path y = Files.write(dir.resolve("y.tsv"), phenotypes);
        Path focal = Files.write(dir.resolve("ids.txt"), List.of("v6","v0"));
        Path output = dir.resolve("out");
        var sink = new PrintStream(new ByteArrayOutputStream());
        int code = MvmapitUnivariateCli.run(new String[]{"--genotypes", x.toString(), "--phenotypes", y.toString(),
                "--trait","score","--variants",focal.toString(),"--out",output.toString()}, sink,sink);
        assertEquals(0, code);
        var rows = Files.readAllLines(output.resolve("results.tsv"));
        assertEquals(3, rows.size());
        String[] first = rows.get(1).split("\t");
        assertEquals("v0", first[0]);
        assertEquals(.7303681509883111, Double.parseDouble(first[10]), 1e-12);
        assertTrue(rows.get(2).endsWith("CONSTANT_VARIANT"));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("excluded"));
        Files.writeString(y, "sample\tscore\ns0\tNaN\n");
        assertThrows(java.io.IOException.class, () -> MvMapitData.read(x,y,"score",null,null));
    }
}
