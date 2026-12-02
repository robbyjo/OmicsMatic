/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.gwas;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import java.util.zip.ZipInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GctbPosteriorSamplesTest {
    @TempDir Path temporary;
    private static final GctbPosteriorSamples.Limits LIMITS =
            new GctbPosteriorSamples.Limits(1_000_000, 1_000_000, 100_000, 1000);

    private static Map<String, byte[]> fixtures() throws Exception {
        var stream = GctbPosteriorSamplesTest.class.getResourceAsStream(
                "/org/jlinalg/gwas/gctb205-posterior/cases.zip");
        assertNotNull(stream, "Complete independent original C++ operator fixtures required");
        var result = new HashMap<String, byte[]>();
        try (var zip = new ZipInputStream(stream)) {
            for (var entry = zip.getNextEntry(); entry != null; entry = zip.getNextEntry())
                assertNull(result.put(entry.getName(), zip.readAllBytes()));
        }
        assertEquals(171, result.size());
        return result;
    }

    private static int exact(String label, String expected, float[] actual, boolean zeroSignUnavailable) {
        String[] fields = expected.split(",");
        assertEquals(fields.length, actual.length, label);
        int unrecoverableZeroSigns = 0;
        for (int i = 0; i < fields.length; i++) {
            float value = Float.intBitsToFloat((int) Long.parseLong(fields[i], 16));
            if (zeroSignUnavailable && value == 0 && actual[i] == 0
                    && Float.floatToIntBits(value) != Float.floatToIntBits(actual[i])) {
                unrecoverableZeroSigns++;
                continue; // Original sparse omission contains no sign bit for this dense zero.
            }
            assertEquals(Float.floatToIntBits(value), Float.floatToIntBits(actual[i]), label + " column " + i);
        }
        return unrecoverableZeroSigns;
    }

    @Test void everyOriginalCppSampleAndPosteriorStatistic() throws Exception {
        var fixtures = fixtures();
        String[] lines = new String(fixtures.get("EXPECTED.tsv"), StandardCharsets.UTF_8).split("\n");
        assertEquals(171, lines.length);
        long cells = 0, records = 0;
        int compared = 0, unrecoverableDenseZeroSigns = 0;
        for (int i = 1; i < lines.length; i++) {
            String[] fields = lines[i].split("\t");
            assertEquals(10, fields.length);
            int chain = Integer.parseInt(fields[1]), burnin = Integer.parseInt(fields[2]);
            int thin = Integer.parseInt(fields[3]), columns = Integer.parseInt(fields[4]);
            Path file = temporary.resolve(fields[0] + ".bin");
            Files.write(file, fixtures.get(fields[0] + ".bin"));
            var result = GctbPosteriorSamples.read(file, chain, burnin, thin, LIMITS);
            assertEquals(chain / thin, result.sampledRows());
            assertEquals(columns, result.columns());
            assertEquals(chain / thin - burnin / thin, result.posteriorArrayRows());
            assertEquals(chain / thin - (burnin + thin - 1) / thin, result.actualPosteriorSamples());
            exact(fields[0] + " mean", fields[5], result.mean(), false);
            exact(fields[0] + " square mean", fields[6], result.squaredMean(), false);
            exact(fields[0] + " nonzero probability", fields[7], result.nonzeroProbability(), false);
            unrecoverableDenseZeroSigns += exact(fields[0] + " last sample", fields[8], result.lastSample(), true);
            exact(fields[0] + " original unclamped SD", fields[9], result.standardDeviations(), false);
            cells += (long) result.sampledRows() * columns;
            records += result.storedRecords();
            compared += 5 * columns;
        }
        assertEquals(57_570, cells);
        assertEquals(22_138, records);
        assertEquals(3, unrecoverableDenseZeroSigns, "Dense negative-zero signs absent from the original stream must remain an explicit limit");
        assertTrue(compared > 10_000);
    }

    @Test void implicitZerosUnalignedBurninAndOriginalNonfiniteArithmetic() throws Exception {
        var fixtures = fixtures();
        Path file = temporary.resolve("source.bin");
        Files.write(file, fixtures.get("case-0.bin"));
        var zero = GctbPosteriorSamples.read(file, 36, 6, 3, LIMITS);
        assertEquals(0, zero.storedRecords());
        assertArrayEquals(new float[7], zero.mean());
        Files.write(file, fixtures.get("case-3.bin"));
        var noActualPosteriorDraw = GctbPosteriorSamples.read(file, 36, 35, 3, LIMITS);
        assertEquals(0, noActualPosteriorDraw.actualPosteriorSamples());
        assertEquals(1, noActualPosteriorDraw.posteriorArrayRows());
        assertArrayEquals(new float[7], noActualPosteriorDraw.mean());
        Files.write(file, fixtures.get("case-4.bin"));
        var nonfinite = GctbPosteriorSamples.read(file, 36, 6, 3, LIMITS);
        assertTrue(Float.isNaN(nonfinite.mean()[0]));
        assertTrue(Float.isNaN(nonfinite.mean()[1]));
        assertTrue(Float.isNaN(nonfinite.mean()[2]));
        assertEquals(Float.POSITIVE_INFINITY, nonfinite.lastSample()[0]);
        assertEquals(Float.NEGATIVE_INFINITY, nonfinite.lastSample()[1]);
        Files.write(file, fixtures.get("case-5.bin"));
        var overflow = GctbPosteriorSamples.read(file, 36, 6, 3, LIMITS);
        assertTrue(Float.isNaN(overflow.standardDeviations()[0]));
    }

    @Test void malformedFinalRecordsAndWholePopulationCapacityAreRefused() throws Exception {
        byte[] original = fixtures().get("case-1.bin");
        Path file = temporary.resolve("source.bin");
        for (int type = 0; type < 6; type++) {
            byte[] changed = original.clone();
            ByteBuffer buffer = ByteBuffer.wrap(changed).order(ByteOrder.LITTLE_ENDIAN);
            switch (type) {
                case 0 -> buffer.putInt(8, 1); // Streaming header does not contain an NNZ count.
                case 1 -> buffer.putInt(changed.length - 4, 0); // Explicit sparse zero, in final record.
                case 2 -> buffer.putInt(changed.length - 12, 12); // Final row outside full population.
                case 3 -> buffer.putInt(changed.length - 8, 7); // Final column outside full population.
                case 4 -> { // Duplicate the preceding record at the end, not an admitted prefix.
                    System.arraycopy(changed, changed.length - 24, changed, changed.length - 12, 12);
                }
                case 5 -> changed = java.util.Arrays.copyOf(changed, changed.length - 1);
                default -> throw new AssertionError();
            }
            Files.write(file, changed);
            assertThrows(IOException.class, () -> GctbPosteriorSamples.read(file, 36, 6, 3, LIMITS), "corruption " + type);
        }
        Files.write(file, original);
        for (var limits : new GctbPosteriorSamples.Limits[] {
                new GctbPosteriorSamples.Limits(original.length - 1, 1000, 1000, 100),
                new GctbPosteriorSamples.Limits(10000, 83, 1000, 100),
                new GctbPosteriorSamples.Limits(10000, 1000, (original.length - 12) / 12 - 1, 100),
                new GctbPosteriorSamples.Limits(10000, 1000, 1000, 6)})
            assertThrows(IOException.class, () -> GctbPosteriorSamples.read(file, 36, 6, 3, limits));
        assertThrows(IllegalArgumentException.class, () -> GctbPosteriorSamples.read(file, 35, 6, 3, LIMITS));
        assertThrows(IllegalArgumentException.class, () -> GctbPosteriorSamples.read(file, 36, 36, 3, LIMITS));
        Thread.currentThread().interrupt();
        try { assertThrows(IOException.class, () -> GctbPosteriorSamples.read(file, 36, 6, 3, LIMITS)); }
        finally { Thread.interrupted(); }
    }
}
