/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.awt.Transparency;
import java.awt.color.ColorSpace;
import java.awt.image.BufferedImage;
import java.awt.image.ComponentColorModel;
import java.awt.image.DataBuffer;
import java.awt.image.DataBufferFloat;
import java.awt.image.ComponentSampleModel;
import java.awt.image.Raster;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import javax.imageio.IIOImage;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MacsiqDonutTest {
    @TempDir Path dir;

    private static BufferedImage unsigned(int width, int... values) {
        BufferedImage img = new BufferedImage(width, values.length/width, BufferedImage.TYPE_USHORT_GRAY);
        img.getRaster().setSamples(0, 0, width, img.getHeight(), 0, values);
        return img;
    }

    private static BufferedImage floats(int width, float... values) {
        int height = values.length/width;
        var color = new ComponentColorModel(ColorSpace.getInstance(ColorSpace.CS_GRAY), false, false,
                Transparency.OPAQUE, DataBuffer.TYPE_FLOAT);
        var model = new ComponentSampleModel(DataBuffer.TYPE_FLOAT, width, height, 1, width, new int[]{0});
        var pixels = Raster.createWritableRaster(model, new DataBufferFloat(values, values.length), null);
        return new BufferedImage(color, pixels, false, null);
    }

    private Path tiff(String name, BufferedImage... images) throws IOException {
        Path file = dir.resolve(name);
        var writer = ImageIO.getImageWritersByFormatName("TIFF").next();
        try (var stream = ImageIO.createImageOutputStream(file.toFile())) {
            writer.setOutput(stream);
            writer.prepareWriteSequence(null);
            for (var image : images) writer.writeToSequence(new IIOImage(image, null, null), null);
            writer.endWriteSequence();
        } finally {
            writer.dispose();
        }
        return file;
    }

    private Map<String,String> inputs(Path labels, String channelTable) throws IOException {
        Path table = dir.resolve("channels.tsv");
        Files.writeString(table, channelTable);
        var values = new HashMap<String,String>();
        values.put("labels", labels.toString());
        values.put("channels", table.toString());
        return values;
    }

    @Test void readsSuppliedPagesAndReportsRawValuesPerSparseLabel() throws Exception {
        var labels = tiff("mask.tif", unsigned(3, 0,0,0,0,0,0), unsigned(3, 65535,0,3,3,0,65535));
        tiff("channels.tif", unsigned(3, 12,9,4,10,9,24), unsigned(3, 15,9,1000,3000,9,45));
        var opts = inputs(labels, "channel\timage\tplane\nA\tchannels.tif\t1\nB\tchannels.tif\t2\n");
        opts.put("label-plane", "2");
        var info = new HashMap<String,Object>();
        MacsiqDonut.run("measure", opts, dir, info, new ArrayList<>());
        assertEquals(List.of("label\tarea_pixels\tcentroid_x_px\tcentroid_y_px\tchannel\tmean_intensity",
                "3\t2\t1.0\t0.5\tA\t7.0", "65535\t2\t1.0\t0.5\tA\t18.0",
                "3\t2\t1.0\t0.5\tB\t2000.0", "65535\t2\t1.0\t0.5\tB\t30.0"),
                Files.readAllLines(dir.resolve("cell-expression.tsv")));
        assertEquals(4L, info.get("rows"));
    }

    @Test void ignoresBackgroundAndKeepsSignedMeasurements() throws Exception {
        var labels = tiff("mask.tif", unsigned(4, 5,0,5,5));
        tiff("signal.tif", floats(4, 1.0e20f,Float.NaN,-1.0e20f,-3f));
        var opts = inputs(labels, "channel\timage\nIF\tsignal.tif\n");
        MacsiqDonut.run("measure", opts, dir, new HashMap<>(), new ArrayList<>());
        assertTrue(Files.readAllLines(dir.resolve("cell-expression.tsv")).get(1).endsWith("\tIF\t-1.0"));
    }

    @Test void failsOnMissingSampleWithinCellAndOnFractionalLabels() throws Exception {
        var labels = tiff("mask.tif", floats(2, 1f,0f));
        tiff("signal.tif", floats(2, Float.NaN,3f));
        var opts = inputs(labels, "channel\timage\nIF\tsignal.tif\n");
        assertTrue(assertThrows(IOException.class, () -> MacsiqDonut.run("measure", opts, dir,
                new HashMap<>(), new ArrayList<>())).getMessage().contains("Nonfinite intensity"));
        tiff("mask.tif", floats(2, 0.25f,0f));
        assertTrue(assertThrows(IOException.class, () -> MacsiqDonut.run("measure", opts, dir,
                new HashMap<>(), new ArrayList<>())).getMessage().contains("integer label"));
    }

    @Test void skipsMissingMaskOrChannelWithoutPublishingPartialMeasurements() throws Exception {
        Path mask = dir.resolve("cells.tif");
        Path channels = dir.resolve("channels.tsv");
        Files.writeString(channels, "channel\timage\nIF\tabsent.tif\n");
        for (String missing : java.util.List.of("cells.tif", "absent.tif")) {
            Path result = dir.resolve("skip-" + missing);
            var bytes = new java.io.ByteArrayOutputStream();
            try (var log = new java.io.PrintStream(bytes)) {
                int code = MacsiqViewCli.run(new String[]{"measure", "--labels", mask.toString(),
                        "--channels", channels.toString(), "--out", result.toString()}, log, log);
                assertEquals(3, code);
            }
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains(missing));
            assertTrue(bytes.toString().contains("SKIP3"));
            assertFalse(Files.exists(result.resolve("cell-expression.tsv")));
            if (!Files.exists(mask)) tiff("cells.tif", unsigned(2, 1, 0));
        }
    }

    @Test void reportsEmptyMaskAndRejectsMismatchedShapeAndRepeatedChannels() throws Exception {
        var empty = tiff("mask.tif", unsigned(2, 0,0));
        tiff("signal.tif", unsigned(2, 0,1));
        var opts = inputs(empty, "channel\timage\nX\tsignal.tif\n");
        var warnings = new ArrayList<String>();
        MacsiqDonut.run("measure", opts, dir, new HashMap<>(), warnings);
        assertEquals(1, warnings.size());
        assertEquals(1, Files.readAllLines(dir.resolve("cell-expression.tsv")).size());
        tiff("signal.tif", unsigned(1, 0,1));
        assertTrue(assertThrows(IOException.class, () -> MacsiqDonut.run("measure", opts, dir,
                new HashMap<>(), new ArrayList<>())).getMessage().contains("width and height"));
        var dup = inputs(empty, "channel\timage\nX\tsignal.tif\nX\tsignal.tif\n");
        assertTrue(assertThrows(IOException.class, () -> MacsiqDonut.run("measure", dup, dir,
                new HashMap<>(), new ArrayList<>())).getMessage().contains("Duplicate channel"));
    }
}
