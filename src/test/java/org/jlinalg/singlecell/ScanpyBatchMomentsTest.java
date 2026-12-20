/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.CancellationException;
import java.util.stream.IntStream;
import org.jlinalg.sequence.SeuratPreprocessing.Matrix;
import org.jlinalg.singlecell.ScanpyHighlyVariableGenes.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class ScanpyBatchMomentsTest {
    private static final List<String> FEATURES = IntStream.range(0, 121)
            .mapToObj(i -> "gene" + (121 - i)).toList();
    private static final List<String> CATEGORIES = List.of("B", "A");
    private static final List<String> LABELS = List.of("A", "B", "B", "A", "A", "B");
    private static final Options TOP = new Options(Flavor.CELL_RANGER, 24, 20, .0125, 3,
            .5, Double.POSITIVE_INFINITY, null, null, Export.ANNDATA);

    // Both batches have a populated row, an empty row and explicit stored zeros.
    // The final feature is all zeros. The preceding feature is absent only in A.
    private static Matrix input() {
        int[] pointers = new int[LABELS.size() + 1], indices = new int[512];
        double[] values = new double[indices.length];
        int stored = 0;
        for (int c = 0; c < LABELS.size(); c++) {
            for (int g = 0; g < FEATURES.size(); g++) {
                if (c == 2 || c == 3 || (c >= 4 && g % 3 != 0)) continue;
                if (c == 0 && g == 119) continue;
                indices[stored] = g;
                values[stored++] = c >= 4 || g == 120 ? 0 : (g + 1.1f) * (c + 1);
            }
            pointers[c + 1] = stored;
        }
        return new Matrix(FEATURES, List.of("c0", "c1", "c2", "c3", "c4", "c5"),
                pointers, Arrays.copyOf(indices, stored), Arrays.copyOf(values, stored));
    }

    private static void stream(Matrix matrix, BatchMoments target) {
        int[] pointers = matrix.columnPointers(), indices = matrix.rowIndices();
        double[] values = matrix.values();
        for (int c = 0; c < LABELS.size(); c++) {
            int batch = CATEGORIES.indexOf(LABELS.get(c));
            target.addCell(batch);
            for (int i = pointers[c]; i < pointers[c + 1]; i++)
                target.add(batch, indices[i], values[i]);
        }
    }

    @Test void streamedStatisticsAndRankingMatchMatrixAcrossProfilesAndExports() {
        Matrix matrix = input();
        for (Profile profile : Profile.values()) {
            for (Options options : List.of(TOP, new Options(Flavor.CELL_RANGER, null, 20, 0,
                    40, -.5, 4, null, null, Export.DATAFRAME))) {
                Result expected = ScanpyHighlyVariableGenes.select(matrix, Storage.CSR, profile,
                        options, new Batches(LABELS, CATEGORIES), Limits.defaults(), () -> false);
                BatchMoments moments = new BatchMoments(FEATURES, CATEGORIES);
                stream(matrix, moments);
                if (profile == Profile.SCANPY_1_9_3) {
                    moments.beginSecondPass();
                    stream(matrix, moments);
                }
                Result result = moments.select(profile, options);
                assertTrue(result.usable());
                assertEquals(expected.features(), result.features());
                assertEquals(expected.warnings(), result.warnings());
                assertArrayEquals(expected.means(), result.means());
                assertArrayEquals(expected.dispersions(), result.dispersions());
                assertArrayEquals(expected.normalizedDispersions(), result.normalizedDispersions());
                assertArrayEquals(expected.selected(), result.selected());
                assertEquals(expected.selectedFeatures(), result.selectedFeatures());
                assertArrayEquals(expected.highlyVariableBatchCounts(), result.highlyVariableBatchCounts());
                assertArrayEquals(expected.highlyVariableIntersection(), result.highlyVariableIntersection());
                for (int b = 0; b < CATEGORIES.size(); b++) {
                    BatchResult ref = expected.batchDiagnostics().get(b);
                    BatchResult got = result.batchDiagnostics().get(b);
                    assertEquals(CATEGORIES.get(b), got.category());
                    assertEquals(3, got.cells());
                    assertArrayEquals(ref.means(), got.means());
                    assertArrayEquals(ref.dispersions(), got.dispersions());
                    assertArrayEquals(ref.normalizedDispersions(), got.normalizedDispersions());
                    assertArrayEquals(ref.binEdges(), got.binEdges());
                    assertArrayEquals(ref.meanBinCodes(), got.meanBinCodes());
                    assertArrayEquals(ref.filteredUnexpressed(), got.filteredUnexpressed());
                    assertArrayEquals(ref.diagnosticSelected(), got.diagnosticSelected());
                    assertEquals(b == 1, got.filteredUnexpressed()[119]);
                    assertTrue(got.filteredUnexpressed()[120]);
                }
                assertThrows(IllegalStateException.class, () -> moments.addCell(0));
                assertThrows(IllegalStateException.class, () -> moments.select(profile, options));
            }
        }
    }

    @Test void storedFloat32IsSquaredBeforePromotionOnlyInCurrentProfile() {
        Matrix matrix = input();
        float x = 1.1f;
        double mean = x / 3.0;
        for (Profile profile : Profile.values()) {
            BatchMoments moments = new BatchMoments(FEATURES, CATEGORIES, true);
            stream(matrix, moments);
            double variance;
            if (profile == Profile.SCANPY_1_9_3) {
                moments.beginSecondPass();
                stream(matrix, moments);
                double d = x - mean;
                variance = (d * d + mean * mean + mean * mean) / 3;
            } else {
                variance = (x * x) / 3.0 - mean * mean;
            }
            Result result = moments.select(profile, TOP);
            assertTrue(result.usable());
            assertEquals(variance * 1.5 / mean, result.batchDiagnostics().get(1).dispersions()[0]);
        }
        BatchMoments m = new BatchMoments(FEATURES, CATEGORIES, true);
        m.addCell(0);
        assertThrows(IllegalArgumentException.class, () -> m.add(0, 0, .1));
    }

    @Test void legacyReplayRequiresIdenticalValuesIndicesBatchesAndRowBoundaries() {
        for (int variant = 0; variant < 4; variant++) {
            BatchMoments m = new BatchMoments(FEATURES, CATEGORIES);
            for (int pass = 0; pass < 2; pass++) {
                int change = pass == 0 ? -1 : variant;
                m.addCell(change == 0 ? 1 : 0);
                m.add(change == 0 ? 1 : 0, change == 1 ? 2 : 1, change == 2 ? 2 : 1);
                m.addCell(1);
                m.addCell(0);
                m.addCell(1);
                if (change == 3) m.addCell(1);
                if (pass == 0) m.beginSecondPass();
            }
            IllegalArgumentException failure = assertThrows(IllegalArgumentException.class,
                    () -> m.select(Profile.SCANPY_1_9_3, TOP));
            assertTrue(failure.getMessage().contains("replay differs"));
        }
    }

    @Test void enforcesProfilePassCountAndFlavor() {
        BatchMoments m = new BatchMoments(FEATURES, CATEGORIES);
        stream(input(), m);
        assertThrows(IllegalArgumentException.class, () -> m.select(Profile.SCANPY_1_9_3, TOP));
        BatchMoments replay = new BatchMoments(FEATURES, CATEGORIES);
        stream(input(), replay);
        replay.beginSecondPass();
        stream(input(), replay);
        assertThrows(IllegalArgumentException.class, () -> replay.select(Profile.SCANPY_1_13_0, TOP));
        BatchMoments wrong = new BatchMoments(FEATURES, CATEGORIES);
        assertThrows(IllegalArgumentException.class, () -> wrong.select(Profile.SCANPY_1_13_0, Options.defaults(Flavor.SEURAT)));
    }

    @Test void invalidStoredValuesAndNoncanonicalIndicesInvalidateStream() {
        for (double value : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, -1}) {
            BatchMoments m = new BatchMoments(FEATURES, CATEGORIES);
            m.addCell(0);
            assertThrows(IllegalArgumentException.class, () -> m.add(0, 0, value));
            assertThrows(IllegalStateException.class, () -> m.select(Profile.SCANPY_1_13_0, TOP));
        }
        for (int feature : new int[]{-1, 0, 1, FEATURES.size()}) {
            BatchMoments m = new BatchMoments(FEATURES, CATEGORIES);
            m.addCell(0);
            m.add(0, 1, 0);
            assertThrows(IllegalArgumentException.class, () -> m.add(0, feature, 1));
        }
        BatchMoments wrong = new BatchMoments(FEATURES, CATEGORIES);
        wrong.addCell(0);
        assertThrows(IllegalArgumentException.class, () -> wrong.add(1, 0, 0));
        assertThrows(IllegalArgumentException.class, () -> new BatchMoments(FEATURES, CATEGORIES).add(0, 0, 1));
        assertThrows(IllegalArgumentException.class, () -> new BatchMoments(FEATURES, CATEGORIES).addCell(2));
    }

    @Test void invalidDimensionsAndMissingBatchesFailClosed() {
        assertThrows(IllegalArgumentException.class, () -> new BatchMoments(List.of("x", "x"), CATEGORIES));
        assertThrows(IllegalArgumentException.class, () -> new BatchMoments(FEATURES, List.of("a", "a")));
        assertThrows(IllegalArgumentException.class, () -> new BatchMoments(FEATURES, List.of(" ")));
        assertThrows(IllegalArgumentException.class, () -> new BatchMoments(FEATURES, List.of()));
        assertThrows(IllegalArgumentException.class, () -> new BatchMoments(Collections.nCopies(100_000, "x"),
                Collections.nCopies(41, "batch")));
        BatchMoments m = new BatchMoments(FEATURES, CATEGORIES);
        m.addCell(0);
        m.addCell(0);
        assertThrows(ArithmeticException.class, m::beginSecondPass);
        BatchMoments singleton = new BatchMoments(FEATURES, List.of("A"));
        singleton.addCell(0);
        assertThrows(ArithmeticException.class, singleton::beginSecondPass);
    }

    @Test void noFallbackForNonuniquePercentiles() {
        BatchMoments m = new BatchMoments(FEATURES, List.of("A"));
        m.addCell(0);
        for (int g = 0; g < FEATURES.size(); g++) m.add(0, g, 1);
        m.addCell(0);
        assertThrows(ArithmeticException.class, () -> m.select(Profile.SCANPY_1_13_0, TOP));
    }

    @Test void interruptedSelectionHasNoPartialResult() {
        BatchMoments m = new BatchMoments(FEATURES, CATEGORIES);
        stream(input(), m);
        Thread.currentThread().interrupt();
        try {
            assertThrows(CancellationException.class, () -> m.select(Profile.SCANPY_1_13_0, TOP));
        } finally {
            Thread.interrupted();
        }
    }
}
