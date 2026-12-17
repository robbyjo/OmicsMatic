/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.IIOImage;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.awt.image.BufferedImage.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.TileProjectionCli.*;

class TileProjectionCliTest {
    @TempDir Path dir;
    private static final String HEADER="cycle\tchannel\ttile\tx_um\ty_um\tpath\n";
    private static final String A="A\tDAPI\tT1\t0\t0\ta.tif\n";
    private static final String B="A\tDAPI\tT2\t1\t0\tb.tif\n";

    void tile(String name,int type,int... values) throws Exception {
        var writer=ImageIO.getImageWritersByFormatName("TIFF").next();
        try (var stream=ImageIO.createImageOutputStream(dir.resolve(name).toFile())) {
            writer.setOutput(stream);
            writer.prepareWriteSequence(null);
            for (int v : values) {
                var image=new BufferedImage(3,2,type);
                for (int y=0;y<2;y++) for (int x=0;x<3;x++) image.getRaster().setSample(x,y,0,v);
                writer.writeToSequence(new IIOImage(image,null,null),null);
            }
            writer.endWriteSequence();
        } finally { writer.dispose(); }
    }

    void tiles() throws Exception {
        tile("a.tif",TYPE_USHORT_GRAY,65535,1);
        tile("b.tif",TYPE_USHORT_GRAY,2,65000);
    }

    Path call(int code,String tsv,String... extra) throws Exception {
        var file=dir.resolve("manifest.tsv");
        if (tsv!=null) Files.writeString(file,tsv);
        Path out=dir.resolve("result");
        var args=new ArrayList<>(List.of("stitch","--input",file.toString(),"--spacing-um","1,1,1","--out",out.toString()));
        args.addAll(List.of(extra));
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes)) {
            int got=run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,got,bytes.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(bytes.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var list=Files.list(out)) {
                assertFalse(list.anyMatch(p->p.toString().endsWith(".tif") || p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private int[] pixels(Path root,String file) throws Exception {
        return CellProfilerTiff.read(root.resolve(file+".ome.tif"),1).labels();
    }

    @Test void maximumAndCoverage() throws Exception {
        tiles();
        var out=call(0,HEADER+A+B);
        assertArrayEquals(new int[]{65535,65535,65535,65000,65535,65535,65535,65000},pixels(out,"projection-0001"));
        assertArrayEquals(new int[]{1,2,2,1,1,2,2,1},pixels(out,"coverage"));
        assertTrue(Files.readString(out.resolve("sources.tsv")).contains(FollowupSupport.hash(dir.resolve("a.tif"))));
    }
    @Test void roundMeanAcrossTilesBeforeProjection() throws Exception {
        tiles();
        assertEquals(32769,pixels(call(0,HEADER+A+B,"--overlap","mean"),"projection-0001")[1]);
    }
    @Test void roundMeanAcrossTilesAfterProjection() throws Exception {
        tiles();
        assertEquals(65268,pixels(call(0,HEADER+A+B,"--overlap","mean","--order","project-first"),"projection-0001")[1]);
    }
    @Test void onePlanePerFile() throws Exception {
        tile("a.tif",TYPE_BYTE_GRAY,10);
        tile("b.tif",TYPE_BYTE_GRAY,255);
        String data=HEADER.stripTrailing()+"\tz\n"+A.stripTrailing()+"\t2\n"+A.replace("a.tif","b.tif").stripTrailing()+"\t1\n";
        assertEquals(255,pixels(call(0,data),"projection-0001")[0]);
    }
    @Test void offGridRejected() throws Exception {
        tiles();
        call(2,HEADER+A+B.replace("\t1\t","\t1.8\t"));
    }
    @Test void optInSnap() throws Exception {
        tiles();
        Path out=call(0,HEADER+A+B.replace("\t1\t","\t1.8\t"),"--snap","true");
        assertEquals(10,pixels(out,"coverage").length);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("snapped"));
    }
    @Test void missingManifest() throws Exception { call(3,null); }
    @Test void missingTile() throws Exception { call(3,HEADER+A); }
    @Test void wrongManifest() throws Exception { call(2,"invalid"); }
    @Test void emptyManifest() throws Exception { call(2,HEADER); }
    @Test void invalidTiff() throws Exception {
        Files.writeString(dir.resolve("a.tif"),"invalid");
        call(2,HEADER+A);
    }
    @Test void rejectColor() throws Exception {
        tile("a.tif",TYPE_3BYTE_BGR,12,13);
        call(2,HEADER+A);
    }
    @Test void rejectMixedBitDepthInSameChannel() throws Exception {
        tile("a.tif",TYPE_BYTE_GRAY,1);
        tile("b.tif",TYPE_USHORT_GRAY,2);
        call(2,HEADER+A+B);
    }
    @Test void rejectDuplicatePlane() throws Exception {
        tiles();
        call(2,HEADER+A+A.replace("a.tif","b.tif"));
    }
    @Test void rejectDuplicatePath() throws Exception {
        tiles();
        call(2,HEADER+A+B.replace("b.tif","a.tif"));
    }
    @Test void rejectMisplacedTile() throws Exception {
        tiles();
        call(2,HEADER+A+B.replace("T2","T1").replace("DAPI","Cy5"));
    }
    @Test void rejectDuplicateFootprint() throws Exception {
        tiles();
        call(2,HEADER+A+B.replace("\t1\t","\t0\t"));
    }
    @Test void rejectIncompleteDepth() throws Exception {
        tile("a.tif",TYPE_USHORT_GRAY,1);
        tile("b.tif",TYPE_USHORT_GRAY,1,2);
        call(2,HEADER+A+B);
    }
    @Test void rejectIncompleteCycle() throws Exception {
        tiles();
        call(2,HEADER+A+B.replace("A\tDAPI","B\tCy5"));
    }
    @Test void rejectMissingTileInChannel() throws Exception {
        tiles();
        call(2,HEADER+A+B.replace("DAPI","Cy5"));
    }
    @Test void rejectAllMissingCycleWithDesign() throws Exception {
        tiles();
        Path plan=Files.writeString(dir.resolve("plan.tsv"),"cycle\tchannel\tdepth\ttiles\nA\tDAPI\t2\t2\nB\tDAPI\t2\t2\n");
        call(2,HEADER+A+B,"--expected",plan.toString());
    }
    @Test void rejectGaps() throws Exception {
        tiles();
        call(2,HEADER+A+B.replace("\t1\t","\t4\t"));
    }
    @Test void maskGaps() throws Exception {
        tiles();
        Path out=call(0,HEADER+A+B.replace("\t1\t","\t4\t"),"--allow-gaps","true");
        assertEquals(0,pixels(out,"coverage")[3]);
        assertEquals(0,pixels(out,"projection-0001")[3]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("2 pixels"));
    }
    @Test void negativeOrigin() throws Exception {
        assertEquals(4,coordinate(-1.312,-1.7,.097,false));
    }
    @ParameterizedTest @ValueSource(strings={"1,2","0,1,2","1,-1,2","1,NaN,1","Infinity,1,1","1,2,3,4"})
    void rejectBadCalibration(String text) {
        assertThrows(IOException.class,()->spacing(text));
    }
}
