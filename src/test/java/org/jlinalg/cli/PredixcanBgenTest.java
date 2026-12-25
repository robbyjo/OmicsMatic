/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PredixcanBgenTest {
    @TempDir Path dir;
    private int serial;
    private static final List<String> IDS = List.of("p_1", "p2", "p3", "p4");
    private static final PredixcanBgen.Sink IGNORE = (id, ref, alt, dose) -> {};

    private static BgenLayout2.Variant variant(String id, String rsid) {
        return new BgenLayout2.Variant(id, rsid, "1", 1200, "T", "A");
    }

    private Path panel(List<String> ids, String codec, BgenLayout2.Variant... variants) throws Exception {
        Path path = dir.resolve("v" + (++serial) + ".bgen");
        BgenLayout2.write(path, ids, List.of(variants), "", 8, codec, false, (i, block) -> {
            // Exact 8-bit grid, deliberately off the 1/16384 PLINK dosage grid.
            block.add(53.0 / 255, 87.0 / 255, 115.0 / 255);
            block.add(1, 0, 0);
            block.add(0, 0, 1);
            block.add(Double.NaN, Double.NaN, Double.NaN);
        });
        return path;
    }

    private static ByteBuffer little(byte[] bytes) {
        return ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
    }

    private Path noEmbeddedIds() throws Exception {
        Path path = panel(IDS, "zlib", variant("var1", "rs1"));
        byte[] original = Files.readAllBytes(path);
        int start = 4 + little(original).getInt(0);
        byte[] external = Arrays.copyOf(original, 24 + original.length - start);
        System.arraycopy(original, start, external, 24, original.length - start);
        little(external).putInt(0, 20).putInt(20, 9);
        return Files.write(path, external);
    }

    @Test void embeddedAxisRetainsSampleNamesAndUnroundedAlleleOneDosage() throws Exception {
        for (String codec : List.of("none", "zlib", "zstd")) {
            Path path = panel(IDS, codec, variant("skip", "rs7"), variant("var1", "rs1"));
            assertEquals(IDS.stream().map(s -> new PredixcanBgen.Sample(s, s)).toList(),
                    PredixcanBgen.samples(path, null));
            var calls = new ArrayList<String>();
            PredixcanBgen.read(path, null, false, Set.of("var1", "rs7"), (id, first, second, dosage) -> {
                calls.add(id);
                assertEquals("T", first);
                assertEquals("A", second);
                assertArrayEquals(new double[]{317.0 / 255, 0, 2, Double.NaN}, dosage, 1e-14);
            });
            assertEquals(List.of("var1"), calls);
            calls.clear();
            PredixcanBgen.read(path, null, true, Set.of("rs7", "rs1", "var1"),
                    (id, first, second, dosage) -> calls.add(id));
            assertEquals(List.of("rs7", "rs1"), calls);
        }
    }

    @Test void oxfordKeepsFamilyAndIndividualColumnsInFileOrder() throws Exception {
        Path path = noEmbeddedIds();
        assertThrows(IOException.class, () -> PredixcanBgen.samples(path, null));
        Path sample = Files.writeString(dir.resolve("test.sample"),
                "ID_1 ID_2 missing\n0 0 0\nB 01 0\nA 01 0\nA 02 0\nC 04 0\n");
        assertEquals(List.of(new PredixcanBgen.Sample("B", "01"), new PredixcanBgen.Sample("A", "01"),
                new PredixcanBgen.Sample("A", "02"), new PredixcanBgen.Sample("C", "04")),
                PredixcanBgen.samples(path, sample));
        var dosage = new ArrayList<double[]>();
        PredixcanBgen.read(path, sample, true, Set.of("rs1"), (id, ref, alt, values) -> dosage.add(values));
        assertEquals(1, dosage.size());
        assertArrayEquals(new double[]{317.0 / 255, 0, 2, Double.NaN}, dosage.get(0), 1e-14);
    }

    @Test void rejectsMisalignedDuplicateAndMalformedSamples() throws Exception {
        Path embedded = panel(IDS, "none", variant("a", "rs1"));
        Path path = noEmbeddedIds();
        Path sample = Files.writeString(dir.resolve("samples.sample"),
                "ID_1 ID_2\n0 0\np2 p2\np_1 p_1\np3 p3\np4 p4\n");
        assertThrows(IOException.class, () -> PredixcanBgen.samples(embedded, sample));
        for (String bad : List.of("ID_1 ID_2\n0 0\nA a\n",
                "ID_1 ID_2\n0 0\nA a\nA a\nB b\nC c\n",
                "ID_1 ID_2\n0 0\nA\nB b\nC c\nD d\n",
                "ID_2 ID_1\n0 0\nA a\nB b\nC c\nD d\n")) {
            Files.writeString(sample, bad);
            assertThrows(IOException.class, () -> PredixcanBgen.samples(path, sample));
        }
        Path repeated = panel(List.of("a", "a", "c", "d"), "none", variant("a", "rs1"));
        assertThrows(IOException.class, () -> PredixcanBgen.samples(repeated, null));
    }

    @Test void selectedKeyCannotFallBackOrBeCountedTwice() throws Exception {
        Path missing = panel(IDS, "none", variant("", "rs1"));
        assertThrows(IOException.class, () -> PredixcanBgen.read(missing, null, false, Set.of("rs1"), IGNORE));
        Path noRsid = panel(IDS, "none", variant("var1", "."));
        assertThrows(IOException.class, () -> PredixcanBgen.read(noRsid, null, true, Set.of("var1"), IGNORE));
        Path repeated = panel(IDS, "none", variant("a", "rs1"), variant("b", "rs1"));
        assertThrows(IOException.class, () -> PredixcanBgen.read(repeated, null, true, Set.of("rs1"), IGNORE));
        var used = new ArrayList<String>();
        PredixcanBgen.read(repeated, null, false, Set.of("a", "b"), (id, ref, alt, dose) -> used.add(id));
        assertEquals(List.of("a", "b"), used);
    }

    @Test void rejectsIndistinguishableAllelesNonDiploidsAndTrailingData() throws Exception {
        Path bad = panel(IDS, "none", new BgenLayout2.Variant("v", "rs1", "1", 10, "A", "A"));
        assertThrows(IOException.class, () -> PredixcanBgen.read(bad, null, false, Set.of("v"), IGNORE));
        Path path = panel(IDS, "none", variant("a", "rs1"));
        byte[] bytes = Files.readAllBytes(path);
        Files.write(path, Arrays.copyOf(bytes, bytes.length + 1));
        assertThrows(IOException.class, () -> PredixcanBgen.read(path, null, false, Set.of("a"), IGNORE));
        // The final uncompressed block has 8 header, 4 ploidy, 2 flags and 8 probability bytes.
        bytes[bytes.length - 14] = 1;
        Files.write(path, bytes);
        assertThrows(IOException.class, () -> PredixcanBgen.read(path, null, false, Set.of("a"), IGNORE));
    }
}
