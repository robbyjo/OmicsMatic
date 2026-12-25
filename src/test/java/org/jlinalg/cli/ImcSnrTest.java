/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class ImcSnrTest {
    @TempDir Path dir;
    private static final String HEADER="image_id\tmarker\timage\tpage\n";
    private static final String MASKED="image_id\tmarker\timage\tpage\tmask\tmask_page\n";
    private static final String FIRST="i\tA\ta.tif\t1";
    private static final String RESULTS="image_id\tmarker\tthreshold\tpixels\tsignal_pixels\tnoise_pixels\tsignal_mean\tnoise_mean\tsnr\tstatus";

    private void gray(String name,int... values) throws IOException {
        var image=new BufferedImage(values.length,1,BufferedImage.TYPE_USHORT_GRAY);
        image.getRaster().setSamples(0,0,values.length,1,0,values);
        assertTrue(ImageIO.write(image,"TIFF",dir.resolve(name).toFile()));
    }

    private void stack(String name,int width,float[]... planes) throws IOException {
        int height=planes[0].length/width;
        var layout=ImarisImageTiff.Layout.forImage(width,height,planes.length,4);
        try (var out=Files.newOutputStream(dir.resolve(name))) {
            ImarisImageTiff.directories(out,layout,width,height,planes.length,32,true,new byte[0]);
            for (float[] plane : planes) {
                assertEquals(width*height,plane.length);
                var bytes=ByteBuffer.allocate(plane.length*4).order(ByteOrder.LITTLE_ENDIAN);
                for (float sample : plane) bytes.putFloat(sample);
                out.write(bytes.array());
            }
        }
    }

    private Path run(int expected,String manifest) throws IOException {
        Path input=dir.resolve("channels.tsv"),out=dir.resolve("out");
        if (manifest!=null) Files.writeString(input,manifest);
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            int rc=ImcPrepareCli.run(new String[]{"snr","--input",input.toString(),"--out",out.toString()},stream,stream);
            assertEquals(expected,rc,log.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected!=0) {
            String status=expected==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(status));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(status));
            for (String name : List.of("planes.tsv","markers.tsv","cells.tsv.gz"))
                assertFalse(Files.exists(out.resolve(name)),name);
        }
        return out;
    }

    private static Map<String,Map<String,String>> table(Path path,String key,String columns) throws IOException {
        try (var file=Files.newInputStream(path);
             var reader=new BufferedReader(new InputStreamReader(path.toString().endsWith(".gz")
                     ? new GZIPInputStream(file) : file,StandardCharsets.UTF_8))) {
            String[] header=reader.readLine().split("\t",-1);
            assertEquals(Set.of(columns.split("\t")),Set.of(header));
            var rows=new HashMap<String,Map<String,String>>();
            for (String line;(line=reader.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                assertEquals(header.length,fields.length);
                var row=new HashMap<String,String>();
                for (int i=0;i<header.length;i++) row.put(header[i],fields[i]);
                assertNull(rows.put(row.get(key),row),line);
            }
            return rows;
        }
    }

    private static Map<String,Map<String,String>> markers(Path out) throws IOException {
        return table(out.resolve("markers.tsv"),"marker","marker\timages\tfinite\tmean_snr\tlog2_mean_snr\tfinite_mean_snr\tmean_signal\tlog2_mean_signal");
    }

    @Test void rawMeansAndArithmeticMeanOfImageRatiosBeforeLog() throws Exception {
        gray("a.tif",1,2,9,10);
        gray("b.tif",1,2,15,16,1,2,15,16);
        Path out=run(0,HEADER+FIRST+"\nj\tA\tb.tif\t1\n");
        assertFalse(Files.exists(out.resolve("cells.tsv.gz")));
        var planes=table(out.resolve("planes.tsv"),"image_id",RESULTS);
        assertEquals(Set.of("i","j"),planes.keySet());
        var first=planes.get("i");
        assertEquals("OK",first.get("status"));
        assertEquals("A",first.get("marker"));
        assertEquals("4",first.get("pixels"));
        assertEquals("2",first.get("signal_pixels"));
        assertEquals("2",first.get("noise_pixels"));
        assertEquals(9.5,Double.parseDouble(first.get("signal_mean")));
        assertEquals(1.5,Double.parseDouble(first.get("noise_mean")));
        assertEquals(19.0/3,Double.parseDouble(first.get("snr")),1e-10);
        assertEquals(31.0/3,Double.parseDouble(planes.get("j").get("snr")),1e-10);
        var marker=markers(out).get("A");
        assertEquals("2",marker.get("images"));
        assertEquals("2",marker.get("finite"));
        assertEquals(25.0/3,Double.parseDouble(marker.get("mean_snr")),1e-10);
        assertEquals(25.0/3,Double.parseDouble(marker.get("finite_mean_snr")),1e-10);
        assertEquals(Math.log(25.0/3)/Math.log(2),Double.parseDouble(marker.get("log2_mean_snr")),1e-10);
    }

    @Test void secondPagesUseWholePlaneThresholdAndExcludeZeroOnlyForCells() throws Exception {
        stack("signal.tif",4,new float[8],new float[]{1.5f,2,9,10,1.5f,2,9,10});
        stack("mask.tif",4,new float[8],new float[]{7,90,7,44,90,0,44,0});
        Path out=run(0,MASKED+"i\tA\tsignal.tif\t2\tmask.tif\t2\n");
        var plane=table(out.resolve("planes.tsv"),"image_id",RESULTS).get("i");
        assertEquals("8",plane.get("pixels"));
        assertEquals(1.75,Double.parseDouble(plane.get("noise_mean")));
        assertEquals(9.5,Double.parseDouble(plane.get("signal_mean")));
        var cells=table(out.resolve("cells.tsv.gz"),"cell_id",RESULTS+"\tcell_id");
        assertEquals(Set.of("7","44","90"),cells.keySet());
        for (var cell : cells.values()) {
            assertEquals("i",cell.get("image_id"));
            assertEquals("A",cell.get("marker"));
            assertEquals(plane.get("threshold"),cell.get("threshold"));
            assertEquals("2",cell.get("pixels"));
        }
        assertEquals("OK",cells.get("7").get("status"));
        assertEquals(6,Double.parseDouble(cells.get("7").get("snr")));
        assertEquals("NO_SIGNAL",cells.get("90").get("status"));
        assertEquals("NO_NOISE",cells.get("44").get("status"));
        assertEquals("NaN",cells.get("90").get("snr"));
        assertEquals("NaN",cells.get("44").get("snr"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void nonfiniteRatiosRemainVisibleAndFiniteSubsetIsExplicit() throws Exception {
        gray("a.tif",1,2,9,10);
        gray("zero.tif",0,0,9,10);
        gray("flat.tif",5,5,5,5);
        Path out=run(0,HEADER+FIRST+"\nj\tA\tzero.tif\t1\nk\tB\tflat.tif\t1\n");
        var planes=table(out.resolve("planes.tsv"),"image_id",RESULTS);
        assertEquals("ZERO_NOISE",planes.get("j").get("status"));
        assertEquals("Inf",planes.get("j").get("snr"));
        assertEquals("CONSTANT",planes.get("k").get("status"));
        assertEquals("NaN",planes.get("k").get("threshold"));
        assertEquals("NaN",planes.get("k").get("snr"));
        var summary=markers(out);
        assertEquals("2",summary.get("A").get("images"));
        assertEquals("1",summary.get("A").get("finite"));
        assertEquals("Inf",summary.get("A").get("mean_snr"));
        assertEquals(19.0/3,Double.parseDouble(summary.get("A").get("finite_mean_snr")),1e-10);
        assertEquals("0",summary.get("B").get("finite"));
        assertEquals("NaN",summary.get("B").get("finite_mean_snr"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @ParameterizedTest @ValueSource(strings={
        HEADER, "marker\timage\tpage\nA\ta.tif\t1\n", HEADER+FIRST+"\n"+FIRST+"\n",
        HEADER+"i\tA\ta.tif\t0\n", HEADER+"i\tA\ta.tif\t2\n", HEADER+"i\tA\ta.tif\n",
        "image_id\tmarker\timage\tpage\tmask\n"+FIRST+"\ta.tif\n",
        "image_id\tmarker\timage\tpage\tmask_page\n"+FIRST+"\t1\n"})
    void malformedOrDuplicatePlane(String manifest) throws Exception {
        gray("a.tif",1,2,9,10);
        run(2,manifest);
    }

    @ParameterizedTest @ValueSource(strings={"other.tif\t1","mask.tif\t2"})
    void changingMaskWithinAnImageIsRejected(String second) throws Exception {
        gray("a.tif",1,2,9,10);
        gray("other.tif",1,1,2,2);
        stack("mask.tif",4,new float[]{1,1,2,2},new float[]{1,2,1,2});
        run(2,MASKED+FIRST+"\tmask.tif\t1\ni\tB\ta.tif\t1\t"+second+"\n");
    }

    @Test void samePixelCountDoesNotProveChannelRegistration() throws Exception {
        gray("a.tif",1,2,9,10);
        stack("square.tif",2,new float[]{1,2,9,10});
        run(2,HEADER+FIRST+"\ni\tB\tsquare.tif\t1\n");
    }

    @Test void rejectFractionalLabels() throws Exception {
        gray("a.tif",1,2,9,10);
        stack("mask.tif",4,new float[]{1,1.25f,2,2});
        run(2,MASKED+FIRST+"\tmask.tif\t1\n");
    }

    @Test void laterMaskSizeFailureDiscardsAllMeasurements() throws Exception {
        gray("a.tif",1,2,9,10);
        gray("mask.tif",1,1,2,2);
        gray("short.tif",1,1,2);
        run(2,MASKED+FIRST+"\tmask.tif\t1\nj\tA\ta.tif\t1\tshort.tif\t1\n");
    }

    @Test void missingManifestSkips() throws Exception { run(3,null); }

    @ParameterizedTest @ValueSource(strings={HEADER+FIRST+"\nj\tA\tabsent.tif\t1\n",
            MASKED+FIRST+"\tabsent.tif\t1\n"})
    void missingImageOrMaskSkips(String manifest) throws Exception {
        gray("a.tif",1,2,9,10);
        run(3,manifest);
    }
}
