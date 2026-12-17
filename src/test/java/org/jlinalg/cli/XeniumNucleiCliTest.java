/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.XeniumNucleiCli.*;

class XeniumNucleiCliTest {
    @TempDir Path dir;
    private static final String HEADER="transcript_id\tfeature_name\tx_location\ty_location\tqv\n";
    private static final String ROW="t1\tGene\t1.5\t1.5\t20\n";

    private Path image(int type,int label) throws IOException {
        Path path=dir.resolve("data.tif");
        var im=new BufferedImage(9,5,type);
        im.getRaster().setSample(1,1,0,label);
        im.getRaster().setSample(7,1,0,label+1);
        ImageIO.write(im,"TIFF",path.toFile());
        return path;
    }

    private Path call(int code,String mode,Path source,String data,String... extra) throws Exception {
        Path table=dir.resolve("points.tsv.gz"),out=dir.resolve("new output");
        if (data!=null) {
            try (var gzip=new GZIPOutputStream(Files.newOutputStream(table))) {
                gzip.write(data.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        var args=new ArrayList<>(List.of(mode,"--input",source.toString(),"--transcripts",table.toString(),
                "--pixel-um","1","--out",out.toString()));
        args.addAll(List.of(extra));
        var buffer=new ByteArrayOutputStream();
        try (var stream=new PrintStream(buffer)) {
            int actual=run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,actual,buffer.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            String marker=code==2?"FAIL2":"SKIP3";
            assertTrue(buffer.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files=Files.list(out)) {
                assertFalse(files.anyMatch(p->p.toString().endsWith(".tsv") || p.toString().endsWith(".tif")));
            }
        }
        return out;
    }

    @Test void decimalEdgesAreHalfOpen() {
        var c=new Calibration(-1.5,0,0.2125);
        assertEquals(3,c.index(-0.8625,-1.5,8));
        assertEquals(2,c.index(-0.862501,-1.5,8));
        assertEquals(-1,c.index(0.2,-1.5,8));
        assertEquals(-1,c.index(-1.501,-1.5,8));
    }
    @Test void otsuUsesLowestMaximizer() {
        assertEquals(5,otsu(new int[]{5,5,5,5,60000,60000}));
        assertEquals(93,otsu(new int[]{93,93,93}));
    }
    @Test void exactEuclideanDistanceToBackgroundAndBorder() {
        int[] pixels=new int[7*7];
        Arrays.fill(pixels,50);
        pixels[8]=0;
        double[] d=distances(new Image(7,7,1,pixels),0);
        assertEquals(8,d[24]);
        assertEquals(0,d[8]);
        assertEquals(1,d[6]);
        assertEquals(2,d[16]);
    }
    @Test void allForegroundHasBorder() {
        int[] pixels=new int[25];
        Arrays.fill(pixels,255);
        assertEquals(9,distances(new Image(5,5,1,pixels),0)[12]);
    }
    @Test void diagonalEightConnectivity() {
        var data=new Image(2,2,1,new int[]{1,0,0,1});
        assertArrayEquals(new int[]{1,0,0,1},segment(data,0,false));
        assertArrayEquals(new int[]{1,0,0,1},segment(data,0,true));
    }
    @Test void touchingBlobsSplitByDistance() {
        int[] pixels={1,1,1,0,1,1,1, 1,1,1,1,1,1,1, 1,1,1,0,1,1,1};
        var image=new Image(7,3,1,pixels);
        assertEquals(2,Arrays.stream(segment(image,0,true)).max().orElseThrow());
        assertEquals(1,Arrays.stream(segment(image,0,false)).max().orElseThrow());
    }
    @Test void filterAtExactlyNinetyFivePercent() {
        int[] pixels=new int[40],labels=new int[40];
        pixels[0]=pixels[20]=pixels[21]=100;
        Arrays.fill(labels,0,20,1);
        Arrays.fill(labels,20,40,2);
        var m=new HashMap<String,Object>();
        filter(labels,pixels,100,0,1,m);
        assertEquals(0,labels[0]);
        assertEquals(1,labels[20]);
        assertEquals(1,m.get("rejected_dim"));
    }
    @Test void calibratedMinimumAreaInclusive() {
        int[] labels={1,1,2};
        filter(labels,new int[]{100,100,100},100,.5,.5,new HashMap<>());
        assertArrayEquals(new int[]{1,1,0},labels);
    }
    @Test void countSuppliedLabelsWithZeroExpansionAndGzip() throws Exception {
        var out=call(0,"count",image(BufferedImage.TYPE_USHORT_GRAY,60000),HEADER+ROW,"--expansion-um","0");
        assertEquals(Files.readString(out.resolve("cell-counts.tsv")),Files.readString(out.resolve("nucleus-counts.tsv")));
        assertTrue(Files.readString(out.resolve("cell-counts.tsv")).contains("60000\tGene\t1"));
        assertEquals(3,Files.readAllLines(out.resolve("nucleus-objects.tsv")).size());
        assertEquals(-1,Files.mismatch(out.resolve("nuclei.tif"),out.resolve("cells.tif")));
    }
    @Test void reassignedByLocationOnly() throws Exception {
        String data=HEADER.stripTrailing()+"\tcell_id\tz_location\n"+ROW.stripTrailing()+"\t999\t-15\n";
        var out=call(0,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),data);
        assertTrue(Files.readString(out.resolve("assignments.tsv")).contains("\t8\t8\tnuclear\ttrue"));
    }
    @Test void preservedGeometryBelowQ20() throws Exception {
        var out=call(0,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER+ROW.replace("20","19.9999"));
        assertTrue(Files.readString(out.resolve("assignments.tsv")).contains("\t8\t8\tnuclear\tfalse"));
        assertEquals(1,Files.readAllLines(out.resolve("cell-counts.tsv")).size());
    }
    @Test void tiesChooseLowerX() throws Exception {
        String data=HEADER+"t0\tGene\t4.5\t1.5\t20\n";
        var out=call(0,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),data,"--expansion-um","3");
        assertTrue(Files.readString(out.resolve("assignments.tsv")).contains("\t0\t8\texpanded\ttrue"));
    }
    @Test void unassignedOutsideImage() throws Exception {
        var out=call(0,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER+"t0\tGene\t9\t1\t20\n");
        assertTrue(Files.readString(out.resolve("assignments.tsv")).contains("\t0\t0\toutside\ttrue"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("outside the image"));
    }
    @Test void defaultCellDistanceIsFifteen() throws Exception {
        var out=call(0,"resegment",image(BufferedImage.TYPE_USHORT_GRAY,500),HEADER+ROW);
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains("expansion_um: 15.0"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("15 um"));
    }
    @Test void emptyAfterFilteringWarns() throws Exception {
        var out=call(0,"resegment",image(BufferedImage.TYPE_BYTE_GRAY,25),HEADER+ROW);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No nuclei remain"));
        assertEquals(1,Files.readAllLines(out.resolve("cell-objects.tsv")).size());
    }
    @Test void missingImage() throws Exception { call(3,"resegment",dir.resolve("missing"),HEADER); }
    @Test void missingTable() throws Exception { call(3,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),null); }
    @Test void invalidImage() throws Exception { call(2,"resegment",Files.writeString(dir.resolve("bad"),"invalid"),HEADER); }
    @Test void rejectColor() throws Exception { call(2,"resegment",image(BufferedImage.TYPE_3BYTE_BGR,8),HEADER+ROW); }
    @Test void duplicateTranscript() throws Exception { call(2,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER+ROW+ROW); }
    @Test void invalidHeader() throws Exception { call(2,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),"invalid"); }
    @Test void unknownFeature() throws Exception {
        Path p=Files.writeString(dir.resolve("panel.tsv"),"feature_name\tfeature_type\nElse\tGene Expression\n");
        call(2,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER+ROW,"--features",p.toString());
    }
    @Test void duplicatePanel() throws Exception {
        Path p=Files.writeString(dir.resolve("panel.tsv"),"feature_name\tfeature_type\nGene\tRNA\nGene\tRNA\n");
        call(2,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER+ROW,"--features",p.toString());
    }
    @ParameterizedTest @ValueSource(strings={"-1","NaN","Infinity"})
    void invalidQuality(String value) throws Exception {
        call(2,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER+ROW.replace("20",value));
    }
    @ParameterizedTest @ValueSource(strings={"-1","NaN","101"})
    void invalidExpansion(String value) throws Exception {
        call(2,"count",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER+ROW,"--expansion-um",value);
    }
    @Test void badOrigin() throws Exception {
        call(2,"resegment",image(BufferedImage.TYPE_BYTE_GRAY,8),HEADER,"--origin-um","0");
    }
}
