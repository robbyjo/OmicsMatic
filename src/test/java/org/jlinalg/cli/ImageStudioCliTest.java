/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ImageStudioCliTest {
    @TempDir Path dir;
    private Path text(String name,String content) throws Exception { return Files.writeString(dir.resolve(name),content); }
    private void tiff(String name,int w,int h,int... values) throws Exception {
        var image=new BufferedImage(w,h,BufferedImage.TYPE_USHORT_GRAY);
        image.getRaster().setSamples(0,0,w,h,0,values);
        assertTrue(ImageIO.write(image,"TIFF",dir.resolve(name).toFile()));
    }
    private int run(String name,String... args) {
        var argv=new ArrayList<>(List.of(args));
        argv.add("--out");argv.add(dir.resolve(name).toString());
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) { return ImageStudioCli.run(argv.toArray(String[]::new),stream,stream); }
    }
    private Map<String,String> row(String out,int row) throws Exception {
        try(var table=IntogenTables.open(dir.resolve(out).resolve("bands.tsv"),List.of("signal"))) {
            return table.getRecords().get(row).toMap();
        }
    }
    private Path channels(String encoding) throws Exception {
        return text("channels.tsv","channel\tpath\tpage\tencoding\n700\timage.tif\t1\t"+encoding+"\n");
    }
    private Path rect(String body) throws Exception {
        return text("regions.tsv","lane\tband\tchannel\trole\tx\ty\twidth\theight\n"+body);
    }
    private void measure(String output,String mode,Path channels,Path regions,String... more) {
        var args=new ArrayList<>(List.of("measure","--channels",channels.toString(),"--regions",regions.toString(),"--background",mode));
        args.addAll(List.of(more));
        assertEquals(0,run(output,args.toArray(String[]::new)),() -> warnings(output));
    }

    private String warnings(String output) {
        try { return Files.readString(dir.resolve(output+"/WARNINGS.md")); }
        catch (Exception ex) { return ex.getMessage(); }
    }

    @Test void userBackgroundEquallyWeightsShapeMeansAndPreservesSignedSignal() throws Exception {
        tiff("image.tif",4,2,1,5,9,13,0,0,5,7);
        var r=rect("a\tband\t700\tband\t0\t1\t2\t1\n"
                +"b\tone\t700\tbackground\t0\t0\t1\t1\n"
                +"b\ttwo\t700\tbackground\t1\t0\t3\t1\n");
        measure("out","user",channels("linear"),r);
        assertEquals("5.0",row("out",0).get("background"));
        assertEquals("-10.0",row("out",0).get("signal"));
        assertEquals("2",row("out",0).get("area"));
    }

    @Test void arbitraryMaskAndNoneRetainTotalsWithoutASignal() throws Exception {
        tiff("image.tif",3,2,10,20,30,40,50,60);
        tiff("labels.tif",3,2,1,0,1,0,1,0);
        var r=text("shapes.tsv","lane\tband\tchannel\trole\tmask\tlabel\na\tb\t700\tband\tlabels.tif\t1\n");
        measure("out","none",channels("linear"),r);
        var row=row("out",0);
        assertEquals("90.0",row.get("total"));
        assertEquals("3",row.get("area"));
        assertEquals("NaN",row.get("signal"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("Total"));
    }

    @Test void directionalAndCompleteBordersUseDifferentPixelSets() throws Exception {
        tiff("image.tif",3,3,100,2,100,4,60,8,100,12,100);
        var r=rect("a\tb\t700\tband\t1\t1\t1\t1\n");
        var c=channels("linear");
        measure("above","average",c,r,"--border-width","1","--border-sides","top-bottom");
        assertEquals("7.0",row("above",0).get("background"));
        measure("sides","median",c,r,"--border-width","1","--border-sides","left-right");
        assertEquals("6.0",row("sides",0).get("background"));
        measure("ring","median",c,r,"--border-width","1");
        assertEquals("56.0",row("ring",0).get("background"));
    }

    @Test void originalExportNormalizesWithinImagesAndOnlySingletonReferenceLanes() throws Exception {
        var file=text("bands.tsv","Image Name\tChannel\tLane Name\tName\tSignal\n"
            +"first\t700\t1\tA\t5\nfirst\t800\t1\tB\t6\nfirst\t700\t2\tA\t10\n"
            +"first\t700\tL\tA\t90\nfirst\t700\tL\tB\t100\nfirst\t800\t3\tT\t1\n"
            +"second\t700\t1\tA\t50\n");
        assertEquals(0,run("out","normalize","--bands",file.toString(),"--normalization-channel","700"));
        assertEquals("12.0",row("out",1).get("normalized_signal"));
        assertEquals("NaN",row("out",3).get("normalization_factor"));
        assertEquals("NaN",row("out",5).get("normalized_signal"));
        assertEquals("50.0",row("out",6).get("normalized_signal"));
    }

    @Test void zeroDenominatorsAndMissingSignalsRemainUndefined() throws Exception {
        var file=text("bands.tsv","lane\tband\tchannel\tsignal\nx\tr\tref\t0\nx\tt\ttarget\t6\ny\tr\tref\t1\nz\tt\ttarget\tNaN\n");
        assertEquals(0,run("out","normalize","--bands",file.toString(),"--normalization-channel","ref"));
        assertEquals("0.0",row("out",1).get("normalization_factor"));
        assertEquals("NaN",row("out",1).get("normalized_signal"));
        assertEquals("NaN",row("out",3).get("signal"));
    }
    @Test void missingInputAndUnsupportedLaneSkipButInvalidRoiFails() throws Exception {
        var c=channels("linear");
        var r=rect("a\tb\t700\tband\t2\t0\t1\t1\n");
        String[] base={"measure","--channels",c.toString(),"--regions",r.toString(),"--background","user"};
        assertEquals(3,run("missing",base));
        tiff("image.tif",1,1,1);
        assertEquals(2,run("invalid",base));
        base[6]="lane";
        assertEquals(3,run("upstream",base));
        for (String name:List.of("missing","invalid","upstream")) {
            assertFalse(Files.exists(dir.resolve(name+"/bands.tsv")));
            assertTrue(Files.isRegularFile(dir.resolve(name+"/WARNINGS.md")));
        }
    }
    @Test void halfFloatIntensityAndSubnormalValues() throws Exception {
        var r=rect("a\tb\t700\tband\t0\t0\t2\t1\n");
        tiff("image.tif",2,1,0x3800,0x4000);
        measure("words","none",channels("binary16-bits"),r);
        assertEquals("2.5",row("words",0).get("total"));
        int entries=10, offset=8+2+12*entries+4;
        var file=ByteBuffer.allocate(offset+4).order(ByteOrder.LITTLE_ENDIAN);
        file.put((byte)'I').put((byte)'I').putShort((short)42).putInt(8).putShort((short)entries);
        for(int[] tag:new int[][]{{256,4,2},{257,4,1},{258,3,16},{259,3,1},{262,3,1},
                {273,4,offset},{277,3,1},{278,4,1},{279,4,4},{339,3,3}})
            file.putShort((short)tag[0]).putShort((short)tag[1]).putInt(1).putInt(tag[2]);
        file.putInt(0).putShort((short)0x3800).putShort((short)0x4000);
        Files.write(dir.resolve("image.tif"),file.array());
        measure("ieee","none",channels("binary16"),r);
        assertEquals("2.5",row("ieee",0).get("total"));
        assertEquals(Math.scalb(1.0,-24),ImageStudioRegions.fromBinary16(1));
        assertEquals(-65504,ImageStudioRegions.fromBinary16(0xfbff));
        assertTrue(Double.isNaN(ImageStudioRegions.fromBinary16(0x7e00)));
    }
}
