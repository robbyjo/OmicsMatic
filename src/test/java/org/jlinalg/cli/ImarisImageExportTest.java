/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ImarisImageExportTest {
    @TempDir Path temp;
    Path ims;

    @BeforeEach void unpack() throws IOException {
        ims = temp.resolve("control.ims");
        try (var raw = getClass().getResourceAsStream("/org/jlinalg/imaris/typed-padded.ims.gz");
             var gzip = new GZIPInputStream(raw)) {
            Files.copy(gzip,ims);
        }
    }

    Path export(int channel, String projection) throws IOException {
        Path dir = Files.createDirectory(temp.resolve("channel-" + channel + "-" + projection));
        var options = Map.of("input",ims.toString(),"timepoint","1","resolution","2",
                "channel",Integer.toString(channel),"projection",projection);
        var warnings = new ArrayList<String>();
        ImarisImageExport.run(options,dir,new HashMap<>(),warnings);
        assertTrue(warnings.isEmpty(),warnings.toString());
        return dir;
    }

    double[][] read(Path dir, int bits, boolean floating) throws IOException {
        var r = ImageIO.getImageReadersByFormatName("TIFF").next();
        try (var in = ImageIO.createImageInputStream(dir.resolve("image.tif").toFile())) {
            r.setInput(in);
            double[][] planes = new double[r.getNumImages(true)][6];
            for (int z = 0; z < planes.length; z++) {
                var image = r.read(z).getRaster();
                assertEquals(3,image.getWidth()); assertEquals(2,image.getHeight());
                assertEquals(bits,image.getSampleModel().getSampleSize(0));
                for (int i = 0; i < 6; i++) {
                    int x = i%3, y = i/3;
                    planes[z][i] = floating ? (double)image.getSampleFloat(x,y,0)
                            : Integer.toUnsignedLong(image.getSample(x,y,0));
                }
            }
            return planes;
        } finally { r.dispose(); }
    }

    @Test void logicalExtentAndUnsignedHighBitsRoundTrip() throws IOException {
        for (int c = 0; c < 3; c++) {
            int bits = 8 << c;
            long half = 1L << (bits - 1), top = 2*half-1;
            Path dir = export(c,"stack");
            var p = read(dir,bits,false);
            assertEquals(2,p.length);
            assertArrayEquals(new double[]{0,half,top,1,2,3},p[0]);
            assertArrayEquals(new double[]{8,half-1,top-1,9,2,1},p[1]);
            var projected = read(export(c,"max"),bits,false);
            assertEquals(1,projected.length);
            assertArrayEquals(new double[]{8,half,top,9,2,3},projected[0]);
            var meta = JsonParser.parseString(Files.readString(dir.resolve("image-metadata.json"))).getAsJsonObject();
            assertEquals("Channel " + c + " β",meta.getAsJsonObject("channel_attributes").get("Name").getAsString());
            assertEquals("[2.0,2.0,3.0]",meta.get("voxel_spacing_xyz").toString());
            assertEquals("nm",meta.get("spatial_unit").getAsString());
            assertEquals("2020-02-03 13:10:12.100",meta.get("timepoint_timestamp").getAsString());
        }
    }

    @Test void floatingStackAndProjectionPreserveScaleAndSpecialValues() throws IOException {
        double[][] stack = read(export(3,"stack"),32,true);
        assertEquals(2,stack.length);
        assertArrayEquals(new double[]{-12,-0.0,Double.NaN,1.25,-11.125,Double.NEGATIVE_INFINITY},stack[0]);
        assertArrayEquals(new double[]{2,-2,22.5,-9,1.5,Double.POSITIVE_INFINITY},stack[1]);
        assertArrayEquals(new double[]{2,-0.0,Double.NaN,1.25,1.5,Double.POSITIVE_INFINITY},
                read(export(3,"max"),32,true)[0]);
    }

    @Test void absentSelectionFailsBeforePixelOutput() throws IOException {
        assertThrows(IOException.class,() -> export(4,"stack"));
        assertFalse(Files.exists(temp.resolve("channel-4-stack/image.tif")));
    }

    @Test void largeStacksUseAlignedLongOffsets() {
        var layout = ImarisImageTiff.Layout.forImage(8192,8192,65,1);
        assertTrue(layout.big());
        assertEquals(0,layout.firstPixel()%8);
        assertEquals(0,layout.directoryBytes()%8);
        assertEquals(layout.firstPixel()+65L*8192*8192,layout.fileBytes());
    }
}
