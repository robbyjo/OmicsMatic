/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.stream.IntStream;
import org.jlinalg.genetics.GeneticPrincipalComponents.*;
import org.junit.jupiter.api.Test;

class GeneticApproximatePcaTest {
    private static final int K = 2, M = 2*K*(K+1), N = 31;
    private static final List<Marker> MARKERS = IntStream.range(0,M)
            .mapToObj(j -> new Marker("v"+j,"A","C")).toList();
    private static final List<SampleId> SAMPLES = samples(N);
    private static final Options MEAN = Options.defaults(K, Missingness.MEAN_IMPUTE);

    private static List<SampleId> samples(int n) {
        return IntStream.range(0,n).mapToObj(i -> new SampleId("F"+(i/3), "I"+i)).toList();
    }

    private static double[][] panel(int n) {
        var random = new Random(4231);
        double[][] calls = new double[M][n];
        for (int j = 0; j < M; j++) {
            for (int i = 0; i < n; i++) calls[j][i] = random.nextInt(3);
            calls[j][(5*j+3)%n] = Double.NaN;
        }
        return calls;
    }

    private static GeneticApproximatePca.Dosages source(double[][] calls) {
        return (j, row) -> System.arraycopy(calls[j], 0, row, 0, row.length);
    }

    private static double[] frequencies() {
        double[] p = new double[M];
        Arrays.fill(p, 0.5);
        return p;
    }

    private static Options options(Limits bounds) {
        return new Options(K, Missingness.MEAN_IMPUTE, 1e-10, 1e-8, bounds);
    }

    @Test void gaussianStartMatchesPlinkAcrossGeneratorRefills() {
        double[][] g = PlinkPcaStart.gaussian(125, 10, 17);
        assertEquals(125, g.length);
        assertEquals(10, g[0].length);
        int[] index = {0,1,2,3,622,623,624,625,1248,1249};
        double[] expected = {0.5649604391499127, -0.6064589232105828, 0.31787363302989147,
                -0.535037679290284, 1.1468843791674033, -2.1443351290916857,
                -0.0011674862718517348, -1.2538389905732552, -0.9739873797750108, 0.16725960091061765};
        for (int i = 0; i < index.length; i++)
            assertEquals(expected[i], g[index[i]/10][index[i]%10], 2e-15, "Gaussian index " + index[i]);
        assertThrows(IllegalArgumentException.class, () -> PlinkPcaStart.gaussian(125, 3, 17));
        assertThrows(IllegalArgumentException.class, () -> PlinkPcaStart.gaussian(0, 10, 17));
    }

    @Test void fullMarkerSketchRecoversMeanImputedExactFitAndProjection() throws IOException {
        double[][] g = panel(N);
        int[] basis = IntStream.range(0,N).toArray();
        double[] p = GeneticPrincipalComponents.estimateFrequencies(g, basis, MEAN.limits()).values();
        var exact = GeneticPrincipalComponents.fit(MARKERS, SAMPLES, g, basis, p, MEAN);
        var result = GeneticApproximatePca.fit(MARKERS, SAMPLES, p, source(g), 17, MEAN);
        var fit = result.model();
        assertEquals(M, result.sketchColumns());
        assertEquals(MARKERS, fit.markers());
        assertEquals(SAMPLES, fit.basisSamples());
        assertArrayEquals(p, fit.frequencies());
        assertEquals(N*N, exact.relationshipMatrix().length);
        assertThrows(IllegalStateException.class, fit::relationshipMatrix);
        assertTrue(exact.spectrum()[M-1] > 1e-8);
        assertArrayEquals(Arrays.copyOf(exact.spectrum(), M), fit.spectrum(), 1e-10);
        assertEquals(K, result.relativeResiduals().length);
        result.relativeResiduals()[0] = 99;
        assertArrayEquals(new double[K], result.relativeResiduals(), 1e-10);
        assertTrue(fit.maximumEigenResidual() < 1e-10);
        assertTrue(fit.maximumOrthogonalityError() < 1e-10);

        // Both methods orient each vector by its largest absolute entry.
        double[][] expected = exact.fittedCoordinates(), fitted = fit.fittedCoordinates();
        double[][] projected = fit.project(MARKERS, SAMPLES, g, MEAN.limits()).coordinates();
        for (int i = 0; i < N; i++) {
            assertArrayEquals(expected[i], fitted[i], 1e-10);
            assertArrayEquals(expected[i], projected[i], 1e-10);
        }
        double[][] referenceWeights = exact.projectionWeights(), weights = fit.projectionWeights();
        for (int j = 0; j < M; j++) assertArrayEquals(referenceWeights[j], weights[j], 1e-10);
        Arrays.fill(p, 0);
        assertArrayEquals(exact.frequencies(), fit.frequencies());
    }

    @Test void largerBasisUsesOnlyThinStorageWithAnExplicitSampleLimit() throws IOException {
        int n = 1025;
        var cohort = samples(n);
        var calls = source(panel(n));
        assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(MARKERS, cohort, frequencies(), calls, 17, MEAN));
        long bytes = 2L * 1024 * 1024;
        var bounds = new Limits(M, n, n, (long) M*n, 3L*M*n*M, (long) (M+n)*M*M, bytes);
        var result = GeneticApproximatePca.fit(MARKERS, cohort, frequencies(), calls, 17, options(bounds));
        assertEquals(n, result.model().fittedCoordinates().length);
        assertEquals(cohort, result.model().basisSamples());
        assertEquals(M, result.model().spectrum().length);
        assertEquals(bounds.maximumPairProducts(), result.work());
        assertTrue(result.bytes() > 0 && result.bytes() <= bytes && bytes < 8L*n*n);
        assertArrayEquals(new double[K], result.relativeResiduals(), 1e-10);
        assertThrows(IllegalStateException.class, result.model()::relationshipMatrix);
    }

    @Test void resourceLimitsAndInvalidSettingsFailBeforeReadingDosages() throws IOException {
        var reference = GeneticApproximatePca.fit(MARKERS, SAMPLES, frequencies(), source(panel(N)), 17, MEAN);
        long cells = (long) M*N, work = reference.work(), bytes = reference.bytes(), svd = (long) (M+N)*M*M;
        GeneticApproximatePca.Dosages unread = (j, row) -> fail("Unexpected dosage read");
        for (var limit : List.of(new Limits(M-1,N,N,cells,work,svd,bytes),
                new Limits(M,N-1,N,cells,work,svd,bytes), new Limits(M,N,N-1,cells,work,svd,bytes),
                new Limits(M,N,N,cells-1,work,svd,bytes), new Limits(M,N,N,cells,work-1,svd,bytes),
                new Limits(M,N,N,cells,work,svd-1,bytes), new Limits(M,N,N,cells,work,svd,bytes-1)))
            assertThrows(IllegalArgumentException.class,
                    () -> GeneticApproximatePca.fit(MARKERS, SAMPLES, frequencies(), unread, 17, options(limit)));
        assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(MARKERS, SAMPLES, frequencies(), unread, 0, MEAN));
        assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(MARKERS, SAMPLES, frequencies(), unread, 17,
                        Options.defaults(K, Missingness.PAIRWISE_COMPLETE)));
        assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(MARKERS.subList(1,M), SAMPLES,
                        Arrays.copyOf(frequencies(), M-1), unread, 17, MEAN));
    }

    @Test void rejectsInvalidIdentitiesAndFrequencies() {
        var markers = new ArrayList<>(MARKERS);
        markers.set(1, new Marker(markers.get(0).id(), "G", "T"));
        var samples = new ArrayList<>(SAMPLES);
        samples.set(1, samples.get(0));
        var calls = source(panel(N));
        assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(markers, SAMPLES, frequencies(), calls, 17, MEAN));
        assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(MARKERS, samples, frequencies(), calls, 17, MEAN));
        assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(MARKERS, SAMPLES, new double[0], calls, 17, MEAN));
        for (double bad : new double[]{0, 1, -0.1, 1.1, Double.NaN, Double.POSITIVE_INFINITY}) {
            double[] p = frequencies();
            p[1] = bad;
            assertThrows(IllegalArgumentException.class,
                    () -> GeneticApproximatePca.fit(MARKERS, SAMPLES, p, calls, 17, MEAN));
        }
    }

    @Test void rejectsInvalidUnfilledAndUnobservedDosagesAndPropagatesReadErrors() {
        for (double bad : new double[]{-0.5, 2.01, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            double[][] g = panel(N);
            g[2][7] = bad;
            assertRejected(source(g));
        }
        assertRejected((j, row) -> Arrays.fill(row, 0, row.length-1, 1.0));
        double[][] noMarker = panel(N), noSample = panel(N);
        Arrays.fill(noMarker[3], Double.NaN);
        for (double[] row : noSample) row[3] = Double.NaN;
        assertRejected(source(noMarker));
        assertRejected(source(noSample));
        var failure = new IOException("stream interrupted");
        assertSame(failure, assertThrows(IOException.class, () -> GeneticApproximatePca.fit(
                MARKERS, SAMPLES, frequencies(), (j, row) -> { throw failure; }, 17, MEAN)));
    }

    @Test void rejectsInsufficientRankAndSplitTiedEigenspace() {
        double[][] rankOne = new double[M][N];
        for (double[] row : rankOne) row[0] = 2;
        assertTrue(assertRejected(source(rankOne)).getMessage().contains("rank"));
        // AF=0.5 makes dosage 1 zero after centering. All M nonzero eigenvalues coincide.
        double[][] tied = new double[M][N];
        for (int j = 0; j < M; j++) {
            Arrays.fill(tied[j], 1);
            tied[j][j] = 2;
        }
        assertTrue(assertRejected(source(tied)).getMessage().contains("tied"));
    }

    private static IllegalArgumentException assertRejected(GeneticApproximatePca.Dosages calls) {
        return assertThrows(IllegalArgumentException.class,
                () -> GeneticApproximatePca.fit(MARKERS, SAMPLES, frequencies(), calls, 17, MEAN));
    }
}
