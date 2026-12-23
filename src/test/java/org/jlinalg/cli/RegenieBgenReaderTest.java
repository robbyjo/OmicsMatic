/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import org.jlinalg.genetics.RegenieTables.Sample;
import org.jlinalg.pipeline.BgenVariantSource;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieBgenReaderTest {
    @TempDir Path dir;
    private static final List<String> IDS = List.of("F_i", "G_j", "H_k");
    private static final String OXFORD = "ID_1 ID_2 missing sex\n0 0 0 D\nF i 0 1\nG j 0 2\nH k 0 NA\n";
    private static final int[] ORDER = {2, 1, 0};
    private int counter;

    private Path file(List<String> ids, int bits, String compression, String... rsids) throws Exception {
        Path path = dir.resolve("example " + counter++ + ".bgen");
        var markers = new ArrayList<BgenLayout2.Variant>();
        for (String rsid : rsids) markers.add(new BgenLayout2.Variant("a", rsid, "1", 123, "A", "C"));
        BgenLayout2.write(path, ids, markers, "", bits, compression, false, (i, block) -> {
            block.add(0.2, 0.4, 0.4);
            block.add(Double.NaN, Double.NaN, Double.NaN);
            block.add(1, 0, 0);
        });
        return path;
    }

    private Path oxford(String text) throws IOException {
        return Files.writeString(dir.resolve("study.sample"), text);
    }

    private RegenieInputs.Genotypes inspect(Path bgen, Path sample) throws IOException {
        return RegenieInputs.inspect("bgen", bgen, sample);
    }

    private static ByteBuffer le(byte[] bytes) {
        return ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
    }

    private static int start(byte[] bytes) {
        return 4 + le(bytes).getInt(0);
    }

    // 3 strings "a", "rs1", "1", position, allele count, two single-letter alleles.
    private static int lengthOffset(byte[] bytes) {
        return start(bytes) + 3 + 5 + 3 + 4 + 2 + 5 + 5;
    }

    private void reject(byte[] bytes) throws IOException {
        var input = inspect(Files.write(dir.resolve("bad.bgen"), bytes), null);
        try (var reader = new RegenieBgen(input)) {
            // Deliberately select just the final genotype. Earlier calls must still be checked.
            assertThrows(IOException.class, () -> reader.next(new int[] {2}, true, new double[1], new double[1]));
        }
    }

    @Test void allProbabilityWidthsPreserveMissingnessOrientationAndSecondMoments() throws Exception {
        for (int bits = 1; bits <= 32; bits++) {
            var path = file(IDS, bits, "none", "rs1", "rs2");
            long scale = (1L << bits) - 1;
            double p0 = Math.round(0.2 * scale) / (double) scale;
            double p1 = Math.round(0.4 * scale) / (double) scale;
            double p2 = 1 - p0 - p1;
            double mu = p1 + 2 * p2;
            // Independent expression for the variance, invariant to reversal of allele order.
            double var = p0 * mu * mu + p1 * Math.pow(1 - mu, 2) + p2 * Math.pow(2 - mu, 2);
            try (var reader = new RegenieBgen(inspect(path, null))) {
                double[] g = new double[3], v = new double[3];
                var m = reader.next(ORDER, true, g, v);
                assertEquals(new RegenieBgen.Marker("1", 123, "a", "rs1", "A", "C", bits), m);
                assertArrayEquals(new double[]{0, Double.NaN, mu}, g, 1e-14);
                assertArrayEquals(new double[]{0, Double.NaN, var}, v, 1e-14);
                assertEquals("rs2", reader.next(ORDER, false, g, v).rsid());
                assertArrayEquals(new double[]{2, Double.NaN, 2 - mu}, g, 1e-14);
                assertArrayEquals(new double[]{0, Double.NaN, var}, v, 1e-14);
                assertNull(reader.next(ORDER, false, g, v));
            }
        }
    }

    @Test void compressedRowsRetainMaskedSamplesAndCallerOrder() throws Exception {
        for (String c : List.of("zlib", "zstd")) {
            var path = file(IDS, 8, c, "rs1", "rs2");
            try (var reader = new RegenieBgen(inspect(path, null))) {
                double[] g = new double[2], v = new double[2];
                reader.next(new int[]{1, 0}, true, g, v);
                assertArrayEquals(new double[]{Double.NaN, 1.2}, g, 1e-14);
                assertArrayEquals(new double[]{Double.NaN, 0.56}, v, 1e-14);
                reader.next(new int[]{0, 2}, false, g, v);
                assertArrayEquals(new double[]{0.8, 2}, g, 1e-14);
                assertArrayEquals(new double[]{0.56, 0}, v, 1e-14);
            }
        }
    }

    @Test void sourceFixturesMatchPipelineDosagesAndRsidAcrossAllBlocks() throws Exception {
        for (String name : List.of("example", "example_3chr")) {
            var path = Path.of(getClass().getResource("/regenie/" + name + ".bgen").toURI());
            Path sample = name.equals("example") ? null : path.resolveSibling(name + ".sample");
            var input = inspect(path, sample);
            var people = RegenieBgen.samples(input);
            assertEquals(500, people.size());
            assertEquals(new RegenieBgen.Person(new Sample("1", "1"), (byte) 0, sample != null), people.get(0));
            int[] selected = {0, 7, 499};
            double[] g = new double[3], v = new double[3];
            try (var reader = new RegenieBgen(input);
                 var other = BgenVariantSource.byRsid(path, null).open(selected)) {
                for (long i = 0; i < input.variants(); i++) {
                    var marker = reader.next(selected, true, g, v);
                    var reference = other.read(1).variants().get(0);
                    assertEquals(reference.id(), marker.rsid());
                    assertArrayEquals(reference.dosages(), g, 1e-12);
                }
                assertNull(reader.next(selected, true, g, v));
                assertNull(other.read(1));
            }
        }
    }

    @Test void embeddedAndOxfordIdentitiesMustUseOneConventionInFileOrder() throws Exception {
        Path pairs = file(IDS, 8, "none", "rs1");
        var sample = oxford(OXFORD);
        var people = RegenieBgen.samples(inspect(pairs, sample));
        assertEquals(new RegenieBgen.Person(new Sample("F", "i"), (byte) 1, true), people.get(0));
        assertEquals(2, people.get(1).sex());
        assertEquals(0, people.get(2).sex());
        var iids = file(List.of("i", "j", "k"), 8, "none", "rs1");
        assertEquals(people, RegenieBgen.samples(inspect(iids, sample)));
        assertThrows(IOException.class, () -> RegenieBgen.samples(inspect(iids, null)));
        var mixed = file(List.of("F_i", "j", "k"), 8, "none", "rs1");
        assertThrows(IOException.class, () -> RegenieBgen.samples(inspect(mixed, sample)));
        oxford(OXFORD.replace("F i 0 1\nG j 0 2", "G j 0 2\nF i 0 1"));
        assertThrows(IOException.class, () -> RegenieBgen.samples(inspect(pairs, sample)));
    }

    @Test void duplicateIidAndAmbiguousEmbeddedKeysFail() throws Exception {
        var ambiguous = file(List.of("F_f_i", "G_j", "H_k"), 8, "none", "rs1");
        assertThrows(IOException.class, () -> RegenieBgen.samples(inspect(ambiguous, null)));
        var people = RegenieBgen.samples(inspect(ambiguous, oxford(OXFORD.replace("F i", "F_f i"))));
        assertEquals(new Sample("F_f", "i"), people.get(0).id());
        var repeated = file(List.of("i", "i", "k"), 8, "none", "rs1");
        assertThrows(IOException.class,
                () -> RegenieBgen.samples(inspect(repeated, oxford(OXFORD.replace("G j", "G i")))));
    }

    @Test void oxfordOnlyHandlesUnknownSexAndRejectsMisplacedOrInvalidSex() throws Exception {
        var path = file(IDS, 8, "zlib", "rs1");
        byte[] old = Files.readAllBytes(path);
        int offset = start(old);
        byte[] bytes = Arrays.copyOf(old, old.length - offset + 24);
        System.arraycopy(old, offset, bytes, 24, old.length - offset);
        le(bytes).putInt(0, 20).putInt(20, 9);
        Files.write(path, bytes);
        assertThrows(IOException.class, () -> inspect(path, null));
        var input = inspect(path, oxford("ID_1 ID_2\n0 0\nF i\nG j\nH k\n"));
        assertFalse(RegenieBgen.samples(input).get(0).hasSex());
        try (var reader = new RegenieBgen(input)) {
            assertEquals("rs1", reader.next(ORDER, true, new double[3], new double[3]).rsid());
        }
        for (String bad : List.of(OXFORD.replace("sex", "trait"), OXFORD.replace("missing sex", "sex missing"),
                                  OXFORD.replace("F i 0 1", "F i 0 3")))
            assertThrows(IOException.class, () -> RegenieBgen.samples(inspect(path, oxford(bad))));
    }

    @Test void malformedEmbeddedIdentifiersAreNotIgnoredWhenOxfordIsPresent() throws Exception {
        Path path = file(IDS, 8, "none", "rs1");
        byte[] original = Files.readAllBytes(path);
        var sample = oxford(OXFORD);
        for (int index : new int[]{24, 28, 32, 34}) {
            byte[] bad = original.clone();
            bad[index] = (byte) 0xff;
            assertThrows(IOException.class, () -> RegenieBgen.samples(inspect(Files.write(path, bad), sample)));
        }
    }

    @Test void metadataCannotChangeVariantIdentityOrInterpretation() throws Exception {
        var path = file(IDS, 8, "none", "rs1");
        byte[] original = Files.readAllBytes(path);
        int off = start(original);
        reject(le(original.clone()).putInt(off + 11, 0).array());
        reject(le(original.clone()).putShort(off + 15, (short) 3).array());
        reject(le(original.clone()).put(off + 26, (byte) 'A').array());
        reject(le(original.clone()).putInt(off + 17, -1).array());
        reject(le(original.clone()).put(off + 5, (byte) 9).array());
        reject(Files.readAllBytes(file(IDS, 8, "none", ".")));
    }

    @Test void noFallbackToPrimaryIdForDuplicateRsids() throws Exception {
        var path = file(IDS, 8, "none", "rs1", "rs1");
        try (var reader = new RegenieBgen(inspect(path, null))) {
            reader.next(ORDER, true, new double[3], new double[3]);
            assertThrows(IOException.class, () -> reader.next(ORDER, true, new double[3], new double[3]));
        }
    }

    @Test void malformedBlockDimensionsPloidyPhaseOrBitsFail() throws Exception {
        var original = Files.readAllBytes(file(IDS, 8, "none", "rs1"));
        int off = lengthOffset(original) + 4;
        for (int i : new int[]{0, 4, 6, 7, 8, 9, 11, 12})
            reject(le(original.clone()).put(off + i, (byte) 1).array());
        reject(le(original.clone()).put(off + 8, (byte) 66).array());
        reject(le(original.clone()).put(off + 12, (byte) 0).array());
        reject(le(original.clone()).put(off + 12, (byte) 33).array());
    }

    @Test void invalidProbabilitiesAndPaddingFailEvenForUnselectedSamples() throws Exception {
        byte[] raw = Files.readAllBytes(file(IDS, 8, "none", "rs1"));
        int probabilities = lengthOffset(raw) + 4 + 13;
        reject(le(raw.clone()).put(probabilities, (byte) 255).array());
        reject(le(raw.clone()).put(probabilities + 2, (byte) 1).array());
        byte[] packed = Files.readAllBytes(file(IDS, 7, "none", "rs1"));
        packed[packed.length - 1] |= (byte) 128;
        reject(packed);
    }

    @Test void truncatedTrailingAndOverflowingLengthsFail() throws Exception {
        for (String c : List.of("none", "zlib", "zstd")) {
            byte[] raw = Files.readAllBytes(file(IDS, 8, c, "rs1"));
            int off = lengthOffset(raw);
            reject(Arrays.copyOf(raw, raw.length - 1));
            reject(Arrays.copyOf(raw, raw.length + 1));
            reject(le(raw.clone()).putInt(off, -1).array());
            reject(le(raw.clone()).putInt(off, 3).array());
            if (!c.equals("none")) {
                reject(le(raw.clone()).putInt(off + 4, -1).array());
                reject(le(raw.clone()).putInt(off + 4, le(raw).getInt(off + 4) + 1).array());
                reject(le(raw.clone()).put(off + 8, (byte) 0).array());
                reject(le(Arrays.copyOf(raw, raw.length + 1)).putInt(off, le(raw).getInt(off) + 1).array());
            }
        }
    }

    @Test void invalidSelectionsAndClosedReaderFail() throws Exception {
        var reader = new RegenieBgen(inspect(file(IDS, 8, "none", "rs1"), null));
        try (reader) {
            double[] g = new double[3], v = new double[3];
            for (int[] bad : List.of(new int[]{0, 1, 3}, new int[]{0, 0, 1}, new int[]{-1, 1, 2}, new int[]{0}))
                assertThrows(IOException.class, () -> reader.next(bad, true, g, v));
            assertThrows(IOException.class, () -> reader.next(ORDER, true, g, g));
        }
        assertThrows(IOException.class, () -> reader.next(ORDER, true, new double[3], new double[3]));
    }
}
