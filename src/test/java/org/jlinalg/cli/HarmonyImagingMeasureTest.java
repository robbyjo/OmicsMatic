/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HarmonyImagingMeasureTest {
    @TempDir Path dir;

    private Path tiff(String name, int width, int[] pixels) throws Exception {
        BufferedImage image = new BufferedImage(width, pixels.length / width, BufferedImage.TYPE_USHORT_GRAY);
        image.getRaster().setSamples(0, 0, width, image.getHeight(), 0, pixels);
        Path file = dir.resolve(name);
        assertTrue(ImageIO.write(image, "tiff", file.toFile()));
        return file;
    }

    private int run(String... args) {
        var argv = new ArrayList<>(List.of("measure", "--no-config", "--no-log"));
        argv.addAll(Arrays.asList(args));
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return HarmonyImagingCli.run(argv.toArray(String[]::new), log, log);
        }
    }

    @Test void measuresOriginalIdsMedianBackgroundAndContainedSpots() throws Exception {
        int[] labels = new int[42], pixels = new int[42], spots = new int[42];
        labels[0] = labels[1] = 3;
        labels[8] = labels[9] = labels[15] = labels[16] = 17;
        labels[18] = labels[19] = 42;
        labels[32] = 83;
        pixels[8] = 2; pixels[9] = 3; pixels[15] = 4; pixels[16] = 21;
        pixels[18] = 9; pixels[19] = 7;
        spots[8] = spots[9] = 700; spots[16] = spots[17] = 701;
        spots[32] = 702; spots[0] = 703; spots[18] = 704;
        int status = run("--image", tiff("signal.tif", 7, pixels).toString(), "--labels", tiff("cells.tif", 7, labels).toString(),
                "--spot-labels", tiff("spots.tif", 7, spots).toString(), "--min-area", "2", "--background", "3",
                "--out", dir.resolve("run").toString());
        assertEquals(0, status);
        var objects = Files.readAllLines(dir.resolve("run/results/objects.tsv"));
        assertEquals(List.of("17\t4\t1.5\t1.5\t18.0\t4.5\t0.5\t1\t1", "42\t2\t4.5\t2.0\t10.0\t5.0\t5.0\t1\t1"), objects.subList(1, objects.size()));
        assertEquals("7\t6\t4\t1\t1\t2\t6\t" + (28.0 / 6) + "\t4.75\t5\t0\t3\t2\t2\t1.0",
                Files.readAllLines(dir.resolve("run/results/field.tsv")).get(1));
        assertTrue(Files.readString(dir.resolve("run/WARNINGS.md")).contains("3 spots"));
    }

    @Test void rawThresholdIsStrictAndEightConnectedAndSupportsNegativeControls() throws Exception {
        int[] raw = new int[25];
        raw[0] = 7; raw[6] = 8; raw[12] = 9; raw[18] = 8; raw[20] = 10;
        Path image = tiff("signal.tif", 5, raw);
        assertEquals(0, run("--image", image.toString(), "--nuclear-image", image.toString(), "--nuclear-threshold", "7",
                "--spot-image", image.toString(), "--spot-threshold", "8", "--min-spot-area", "2", "--out", dir.resolve("raw").toString()));
        assertEquals("1\t3\t2.0\t2.0\t25.0\t" + (25.0 / 3) + "\t8.0\t0\t0", Files.readAllLines(dir.resolve("raw/results/objects.tsv")).get(1));
        assertEquals(List.of("1\t1\t2\t1", "2\t2\t3\t1", "3\t3\t4\t1"), Files.readAllLines(dir.resolve("raw/results/regions.tsv")).subList(1, 4));
        assertEquals(0, run("--image", image.toString(), "--nuclear-image", image.toString(), "--nuclear-threshold", "20", "--out", dir.resolve("empty").toString()));
        assertTrue(Files.readString(dir.resolve("empty/results/field.tsv")).contains("\t0\t0\tNA\tNA\tNA\tNA"));
        assertTrue(Files.exists(dir.resolve("empty/WARNINGS.md")));
    }

    @Test void optionalInstrumentTimestampPreservesEssentialPixelTags() throws Exception {
        // The original Phenix timestamps have a 25-byte ASCII field. TIFF baseline expects 20.
        int[][] fields = {
            {256, 4, 1, 2}, {257, 4, 1, 2}, {258, 3, 1, 16}, {259, 3, 1, 1}, {262, 3, 1, 1},
            {273, 4, 1, 159}, {277, 3, 1, 1}, {278, 4, 1, 2}, {279, 4, 1, 8}, {306, 2, 25, 134}
        };
        var buffer = java.nio.ByteBuffer.allocate(167).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        buffer.put((byte) 'I').put((byte) 'I').putShort((short) 42).putInt(8).putShort((short) fields.length);
        for (int[] field : fields) {
            buffer.putShort((short) field[0]).putShort((short) field[1]).putInt(field[2]).putInt(field[3]);
        }
        buffer.putInt(0);
        buffer.put("2025:06:01 10:00:00.0000".getBytes(java.nio.charset.StandardCharsets.US_ASCII)).put((byte) 0);
        buffer.putShort((short) 1).putShort((short) 500).putShort((short) 40000).putShort((short) 65535);
        Path input = Files.write(dir.resolve("instrument-optional-date.tif"), buffer.array());
        var plane = CellProfilerTiff.read(input, 1);
        assertEquals(16, plane.bits());
        assertArrayEquals(new double[]{1, 500, 40000, 65535}, plane.samples());
        buffer.putInt(10 + 4 * 12 + 8, 0); // WhiteIsZero remains unsupported.
        Files.write(input, buffer.array());
        assertThrows(java.io.IOException.class, () -> CellProfilerTiff.read(input, 1));
    }

    @Test void missingInputSkipsAndMisalignedTiffsFailWithoutResults() throws Exception {
        Path image = tiff("image.tif", 3, new int[9]);
        assertEquals(3, run("--image", image.toString(), "--labels", dir.resolve("absent").toString(), "--out", dir.resolve("skip").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("skip/results")));
        assertEquals(2, run("--image", image.toString(), "--labels", tiff("mismatch.tif", 2, new int[4]).toString(), "--out", dir.resolve("fail").toString()));
        assertTrue(Files.readString(dir.resolve("fail/WARNINGS.md")).contains("Plane dimensions"));
        assertFalse(Files.exists(dir.resolve("fail/results")));
        assertEquals(2, run("--image", image.toString(), "--labels", image.toString(), "--nuclear-threshold", "4", "--out", dir.resolve("bad").toString()));
        assertEquals(0, run("--help"));
    }
}
