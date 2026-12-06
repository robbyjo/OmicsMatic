/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import javax.imageio.ImageIO;
import org.jlinalg.spatial.CellProfilerIntensity;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CellProfilerMeasureCliTest {
    private static final int[] LABELS={1,1,0,1,1,0,2,0,4};
    private static final float[] PIXELS={1,2,0,3,4,0,10,0,0};
    @TempDir Path dir;

    @Test void sourceQuartilesUseObjectSizeAndEdgesIgnoreTheFrame() {
        var r=CellProfilerIntensity.measure(LABELS,3,3,PIXELS,3,3,null);
        assertEquals(4,r.maximumLabel());
        assertFalse(r.objects().containsKey(3));
        var first=r.objects().get(1);
        assertEquals(4,first.pixels());
        assertEquals(3,first.edgePixels());
        assertArrayEquals(new double[]{10,2.5,Math.sqrt(1.25),1,4,9,3,Math.sqrt(2.0/3),2,4,
                Math.sqrt(.05),2,3,1,4},first.values(),1e-12);
        assertTrue(Double.isNaN(r.objects().get(4).values()[10]));
    }

    @Test void roiExclusionAndCroppingRetainSourceObjectNumbers() {
        var r=CellProfilerIntensity.measure(LABELS,3,3,new float[]{2,9,12,7},2,2,new boolean[]{true,false,false,false});
        assertEquals(4,r.maximumLabel());
        assertEquals(1,r.objects().get(1).pixels());
        assertEquals(0,r.objects().get(1).edgePixels());
        assertEquals(0,r.objects().get(1).values()[6]);
        assertEquals(0,r.objects().get(2).pixels());
        assertTrue(Double.isNaN(r.objects().get(2).values()[1]));
        assertEquals(0,r.objects().get(2).values()[3]);
        var empty=CellProfilerIntensity.measure(LABELS,3,3,PIXELS,3,3,new boolean[9]);
        assertArrayEquals(new double[15],empty.objects().get(1).values());
    }

    @Test void genuineTiffChannelTablePreservesDtypeScalingAndInputIds() throws Exception {
        Path labels=dir.resolve("labels.tif"),signal=dir.resolve("image.tif");
        tiff(labels,LABELS);tiff(signal,new int[]{1,2,0,3,4,0,10,0,0});
        Path table=dir.resolve("channels.tsv");
        Files.writeString(table,"image_name\timage\tplane\tdivisor\nRaw\timage.tif\t1\t1\nScaled\timage.tif\t1\tauto\n");
        var destination=dir.resolve("run");
        var buffer=new ByteArrayOutputStream();
        try (var output=new PrintStream(buffer,true,StandardCharsets.UTF_8)) {
            String[] args={"measure","--labels",labels.toString(),"--channels",table.toString(),"--out",destination.toString()};
            assertEquals(0,CellProfilerMeasureCli.run(args,output,output),buffer.toString(StandardCharsets.UTF_8));
            var lines=Files.readAllLines(destination.resolve("results/objects.tsv"));
            assertEquals(5,lines.size());
            var names=java.util.List.of(lines.get(0).split("\t"));
            String[] first=lines.get(1).split("\t");
            assertEquals(10,Double.parseDouble(first[names.indexOf("Intensity_IntegratedIntensity_Raw")]));
            assertEquals(10.0/65535,Double.parseDouble(first[names.indexOf("Intensity_IntegratedIntensity_Scaled")]),1e-11);
            assertEquals("0.0",lines.get(3).split("\t")[names.indexOf("Intensity_MeanIntensity_Scaled")]);
            assertTrue(Files.exists(destination.resolve("WARNINGS.md")));
            assertEquals(2,CellProfilerMeasureCli.run(args,output,output));
            assertEquals(3,CellProfilerMeasureCli.run(new String[]{"measure","--labels",dir.resolve("absent").toString(),
                    "--image",signal.toString(),"--out",dir.resolve("skip").toString()},output,output));
        }
    }


    @Test void signedByteTiffSamplesRetainTheirSignBeforeScaling() {
        var image = new BufferedImage(4, 1, BufferedImage.TYPE_BYTE_GRAY);
        // ImageIO exposes signed TIFF bytes as unsigned raster samples.
        image.getRaster().setSamples(0, 0, 4, 1, 0, new int[]{128, 255, 0, 127});
        var signed = new CellProfilerTiff(image.getRaster(), 8, 2);
        assertArrayEquals(new float[]{-128, -1, 0, 127}, signed.intensity("1"));
        assertArrayEquals(new float[]{0, 127f / 255, 128f / 255, 1}, signed.intensity("auto"));
        assertThrows(java.io.IOException.class, signed::labels);
    }

    private static void tiff(Path path,int[] values) throws Exception {
        var image=new BufferedImage(3,3,BufferedImage.TYPE_USHORT_GRAY);
        image.getRaster().setSamples(0,0,3,3,0,values);
        assertTrue(ImageIO.write(image,"TIFF",path.toFile()));
    }
}
