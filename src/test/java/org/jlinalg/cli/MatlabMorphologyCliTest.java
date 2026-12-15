/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MatlabMorphologyCliTest {
    @TempDir Path temp;

    private Path mrc(String name, int nx, int ny, ByteOrder endian, float... values) throws IOException {
        ByteBuffer b = ByteBuffer.allocate(1024 + 16 + values.length * 4).order(endian);
        b.putInt(0, nx).putInt(4, ny).putInt(8, values.length / (nx * ny)).putInt(12, 2);
        b.putInt(64, 1).putInt(68, 2).putInt(72, 3).putInt(92, 16);
        b.put(208, (byte)'M').put(209, (byte)'A').put(210, (byte)'P').put(211, (byte)' ');
        b.put(212, (byte)(endian == ByteOrder.LITTLE_ENDIAN ? 0x44 : 0x11));
        b.position(1040);
        for (float v : values) b.putFloat(v);
        Path file = temp.resolve(name);
        Files.write(file, b.array());
        return file;
    }

    @Test void largestEightConnectedEllipseAndFirstTieUseMatlabPixelOrder() throws IOException {
        Path input = mrc("pairs.mrc", 4, 4, ByteOrder.LITTLE_ENDIAN,
                0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0);
        try (var stack = new MatlabMorphology.Stack(input, false)) {
            var r = stack.measure(1);
            assertEquals(2, r.components());
            assertEquals(4, r.foreground());
            assertEquals(2, r.area());
            assertEquals(1.5, r.cx());
            assertEquals(3.5, r.cy());
            assertEquals(-45, r.orientation(), 1e-12);
            assertEquals(4 * Math.sqrt(7d / 12), r.major(), 1e-12);
            assertEquals(4 * Math.sqrt(1d / 12), r.minor(), 1e-12);
            assertEquals(Math.sqrt(6d / 7), r.eccentricity(), 1e-12);
            assertEquals(127d / 255, r.threshold(), 1e-14);
        }
        try (var stack = new MatlabMorphology.Stack(input, true)) {
            var transposed = stack.measure(1);
            // The other equal-area region now has the first column-major pixel.
            assertEquals(1.5, transposed.cx());
            assertEquals(4, transposed.cy());
            assertEquals(0, transposed.orientation());
        }
    }

    @Test void normalEntryReportsUnitsEmptySectionsAndOptionalMask() throws IOException {
        Path input = mrc("raw.mrc", 3, 2, ByteOrder.BIG_ENDIAN, 0, 1.2f, 1, 0, 0, 0,
                -0.1f, 0, 0, 0, 0, 0);
        Path out = temp.resolve("out");
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(0, MatlabMorphologyCli.run(new String[]{"measure", "--input", input.toString(),
                    "--out", out.toString(), "--angstrom-per-pixel", "2", "--masks", "true"}, log, log));
        }
        var rows = Files.readAllLines(out.resolve("measurements.tsv"));
        assertEquals(3, rows.size());
        String[] first = rows.get(1).split("\t");
        assertEquals("OK", first[1]);
        assertEquals("2", first[5]);
        assertEquals(1, Double.parseDouble(first[6]));
        assertEquals(2.5, Double.parseDouble(first[7]));
        assertEquals(90, Double.parseDouble(first[8]));
        assertEquals(2 * Double.parseDouble(first[9]), Double.parseDouble(first[11]));
        assertEquals("1", first[15]);
        assertTrue(rows.get(2).startsWith("2\tEMPTY\t"));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        byte[] image = Files.readAllBytes(out.resolve("masks/section-00001.pgm"));
        assertArrayEquals(new byte[]{0,0,-1,0,-1,0}, Arrays.copyOfRange(image, image.length - 6, image.length));
    }

    @Test void nonfiniteAndTruncatedPayloadsFailWithoutInventingMeasurements() throws IOException {
        Path file = mrc("bad.mrc", 2, 2, ByteOrder.LITTLE_ENDIAN, 0, 1, Float.NaN, 0);
        try (var stack = new MatlabMorphology.Stack(file, false)) {
            assertThrows(IOException.class, () -> stack.measure(1));
        }
        byte[] contents = Files.readAllBytes(file);
        Files.write(file, Arrays.copyOf(contents, contents.length - 1));
        assertThrows(IOException.class, () -> new MatlabMorphology.Stack(file, false));
    }
}
