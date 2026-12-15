/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SteinbockNativeTest {
    @TempDir Path dir;

    private static void tiff(Path file, int w, int h, float[]... planes) throws Exception {
        var layout = ImarisImageTiff.Layout.forImage(w,h,planes.length,4);
        try (OutputStream out = Files.newOutputStream(file)) {
            ImarisImageTiff.directories(out,layout,w,h,planes.length,32,true);
            for (var plane : planes) {
                var bytes = ByteBuffer.allocate(plane.length*4).order(ByteOrder.LITTLE_ENDIAN);
                for (float value : plane) bytes.putFloat(value);
                out.write(bytes.array());
            }
        }
    }

    private int run(String... args) throws Exception {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return SteinbockCli.run(args,stream,stream);
        }
    }

    @Test void indexedScipyAggregationsIncludeSparseUnsignedLabelsAndOmitBackground() {
        var labels = new SteinbockIntensities(new int[]{0,-1,7,7,-1,7});
        double[] channel = {100,2,1,4,6,7};
        assertArrayEquals(new long[]{7,4294967295L}, labels.objects());
        String[] methods = {"mean","sum","min","max","median","var","std"};
        double[][] expected = {{4,4},{12,8},{1,2},{7,6},{4,4},{6,4},{Math.sqrt(6),2}};
        for (int i = 0; i < methods.length; i++)
            assertArrayEquals(expected[i], labels.measure(channel,SteinbockIntensities.Aggregate.parse(methods[i]),true), 1e-13);
        assertThrows(IllegalArgumentException.class,() -> labels.measure(new double[2],SteinbockIntensities.Aggregate.MEAN,true));
    }

    @Test void nanHandlingFollowsIndexedSortAndStandardAccumulation() {
        var group = new SteinbockIntensities(new int[]{1,1,1,2});
        double[] v = {Double.NaN,2,3,Double.POSITIVE_INFINITY};
        assertArrayEquals(new double[]{2,Double.POSITIVE_INFINITY},group.measure(v,SteinbockIntensities.Aggregate.MIN,true));
        assertArrayEquals(new double[]{Double.NaN,Double.POSITIVE_INFINITY},group.measure(v,SteinbockIntensities.Aggregate.MAX,true));
        assertArrayEquals(new double[]{3,Double.POSITIVE_INFINITY},group.measure(v,SteinbockIntensities.Aggregate.MEDIAN,true));
        assertArrayEquals(new double[]{Double.NaN,Double.NaN},group.measure(v,SteinbockIntensities.Aggregate.VAR,true));
    }

    @Test void mirrorBoundaryAndStrictThresholdUseOriginalNeighbors() {
        double[] raw = {60,10,70,2,0,6,0,4,0};
        float[] output = new float[9];
        assertEquals(1,SteinbockHotPixels.filter(raw,output,3,3,50));
        assertArrayEquals(new float[]{60,10,10,2,0,6,0,4,0},output);
        assertEquals(0,SteinbockHotPixels.filter(new double[]{900},new float[1],1,1,50));
    }

    @Test void batchPairsImagesAndMasksAndRetainsPanelOrder() throws Exception {
        Path images = Files.createDirectory(dir.resolve("img"));
        Path masks = Files.createDirectory(dir.resolve("masks"));
        tiff(images.resolve("roi.ome.tiff"),3,2,new float[]{1,2,3,4,5,6},new float[]{10,20,30,40,50,60});
        tiff(masks.resolve("roi.tiff"),3,2,new float[]{0,2,2,4,4,4});
        Path panel = Files.writeString(dir.resolve("panel.csv"),"channel;name;keep\n170Er;Marker A;1\n171Yb;drop;0\n172Yb;Marker B;1\n");
        Path out = dir.resolve("result");
        assertEquals(0,run("measure","--images",images.toString(),"--masks",masks.toString(),"--panel",panel.toString(),"--out",out.toString()));
        assertEquals(List.of("Object,Marker A,Marker B","2,2.5,25.0","4,5.0,50.0"),Files.readAllLines(out.resolve("intensities/roi.csv")));
        assertEquals(3,Files.readAllLines(out.resolve("regionprops/roi.csv")).size());
    }

    @Test void uint16ClipsAndUint32PreservesLargerLabels() throws Exception {
        Path mask = dir.resolve("mask.tiff");
        tiff(mask,4,1,new float[]{65536,65535,1.5f,-2});
        var image = SteinbockImage.open(mask);
        var warnings = new ArrayList<String>();
        assertArrayEquals(new int[]{65535,65535,2,0},image.labels(false,warnings));
        assertFalse(warnings.isEmpty());
        assertArrayEquals(new int[]{65536,65535,2,0},image.labels(true,warnings));
    }

    @Test void filterOutputRoundTripsAsAnIndependentChannelStack() throws Exception {
        Path image = dir.resolve("spots.tif");
        tiff(image,3,3,new float[]{0,1,2,3,90,4,0,1,0},new float[]{8,8,8,8,8,8,8,8,8});
        Path out = dir.resolve("filtered");
        assertEquals(0,run("hot-pixels","--image",image.toString(),"--out",out.toString()));
        var result = SteinbockImage.open(out.resolve("img/spots.tiff"));
        assertEquals(2,result.channels());
        try (var stream = javax.imageio.ImageIO.createImageInputStream(result.file().toFile())) {
            var reader = javax.imageio.ImageIO.getImageReaders(stream).next();
            try {
                reader.setInput(stream);
                var tags = javax.imageio.plugins.tiff.TIFFDirectory.createFromMetadata(reader.getImageMetadata(0));
                assertTrue(tags.getTIFFField(270).getAsString(0).contains("channels=2"));
            } finally { reader.dispose(); }
        }
        assertArrayEquals(new double[]{0,1,2,3,4,4,0,1,0},result.values(0,true));
        assertArrayEquals(new double[]{8,8,8,8,8,8,8,8,8},result.values(1,true));
    }

    @Test void failedOrSkippedAcquisitionLeavesNoPartialTables() throws Exception {
        Path images = Files.createDirectory(dir.resolve("img")), masks = Files.createDirectory(dir.resolve("masks"));
        tiff(images.resolve("first.tif"),2,2,new float[]{1,1,2,2});
        tiff(images.resolve("second.tif"),2,2,new float[]{1,3,4,5});
        tiff(masks.resolve("first.tif"),2,2,new float[]{1,1,2,2});
        Path panel = Files.writeString(dir.resolve("panel.csv"),"channel,name\n165Ho,marker\n");
        Path skip = dir.resolve("skip");
        assertEquals(3,run("measure","--images",images.toString(),"--masks",masks.toString(),"--panel",panel.toString(),"--out",skip.toString()));
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("second"));
        assertFalse(Files.exists(skip.resolve("intensities")));
        tiff(masks.resolve("second.tif"),1,2,new float[]{1,1});
        Path fail = dir.resolve("fail");
        assertEquals(2,run("measure","--images",images.toString(),"--masks",masks.toString(),"--panel",panel.toString(),"--out",fail.toString()));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("dimensions"));
        assertFalse(Files.exists(fail.resolve("regionprops")));
    }
}
