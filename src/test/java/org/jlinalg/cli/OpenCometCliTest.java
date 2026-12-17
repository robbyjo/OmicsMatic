/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class OpenCometCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream log=new ByteArrayOutputStream();
    private static final String HEADER="object\tstatus\tregion\tx\tpixels\tintensity_sum\n";
    private static final String PROFILE="""
            a\tnormal\tcomet\t5\t1\t10
            a\tnormal\tcomet\t6\t1\t10
            a\tnormal\tcomet\t7\t1\t30
            a\tnormal\tcomet\t8\t1\t30
            a\tnormal\tcomet\t9\t1\t0
            a\tnormal\thead\t5\t1\t10
            a\tnormal\thead\t6\t1\t10
            a\tnormal\ttail\t7\t1\t30
            a\tnormal\ttail\t8\t1\t30
            a\tnormal\ttail\t9\t1\t0
            """;
    private static final String HEAD_ONLY="b\tnormal\tcomet\t0\t1\t9\nb\tnormal\thead\t0\t1\t9\n";

    private int run(String input) throws IOException {
        var file=dir.resolve("input.tsv");
        if (input!=null) Files.writeString(file,HEADER+input);
        var stream=new PrintStream(log);
        return OpenCometCli.run(new String[]{"measure","--input",file.toString(),"--out",dir.resolve("out").toString()},
                stream,stream);
    }

    private String read(String file) throws IOException {return Files.readString(dir.resolve("out").resolve(file));}
    private String[] values() throws IOException {return read("measurements.tsv").lines().skip(1).findFirst().orElseThrow().split("\t");}

    @Test void strictHalfCrossingAndFractionalMoment() throws IOException {
        assertEquals(0,run(PROFILE));
        var row=values();
        assertEquals("6",row[18]);
        assertEquals("8",row[19]);
        assertEquals("75.0",row[15]);
        assertEquals("2.25",row[16]);
        assertEquals("1.5",row[17]);
        assertTrue(read("summary.tsv").contains("normal\tolive_moment\t1\t1.5\t1.5\t0.0"));
    }

    @Test void independentTailMaskAffectsCentroidOnly() throws IOException {
        assertEquals(0,run(PROFILE.replace("tail\t8\t1\t30","tail\t8\t1\t10")));
        var row=values();
        assertEquals("60.0",row[14]);
        assertEquals("7",row[19]);
        assertEquals("0.75",row[17]);
        assertTrue(read("WARNINGS.md").contains("Independent ROI totals"));
    }

    @Test void absentTailUsesHeadCoordinate() throws IOException {
        assertEquals(0,run(HEAD_ONLY));
        var row=values();
        assertEquals("0.0",row[17]);
        assertEquals(row[18],row[19]);
    }

    @Test void zeroSignalTailRunsPastLastColumn() throws IOException {
        assertEquals(0,run(PROFILE.replace("\t30\n","\t0\n")));
        assertEquals("10",values()[19]);
        assertTrue(read("WARNINGS.md").contains("zero intensity"));
    }

    @Test void pluginMedianAndConventionalMedian() throws IOException {
        assertEquals(0,run(PROFILE+HEAD_ONLY.replace("normal","outlier")));
        var summary=read("summary.tsv");
        assertTrue(summary.contains("normal\tcomet_area\t1\t5.0"));
        assertTrue(summary.contains("normal+outlier\tcomet_area\t2\t3.0\t1.5\t"));
        assertTrue(summary.lines().anyMatch(s->s.startsWith("normal+outlier\tcomet_area") && s.endsWith("\t3.0")));
        assertTrue(log.toString().contains("1.5 times"));
    }

    private void reject(String table) throws IOException {
        assertEquals(2,run(table));
        assertTrue(log.toString().contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("out/measurements.tsv")));
    }
    @Test void inconsistentStatus() throws IOException {reject(PROFILE.replaceFirst("normal","outlier"));}
    @Test void missingColumn() throws IOException {reject(PROFILE.replace("comet\t6","comet\t7"));}
    @Test void exceedByteIntensity() throws IOException {reject(PROFILE.replace("\t30\n","\t256\n"));}
    @Test void missingTail() throws IOException {reject(PROFILE.substring(0,PROFILE.indexOf("a\tnormal\ttail")));}
    @Test void noObjectSignal() throws IOException {reject(HEAD_ONLY.replace("\t9\n","\t0\n"));}
    private String plane(String name,int... values) throws IOException {
        var image=new java.awt.image.BufferedImage(values.length,1,java.awt.image.BufferedImage.TYPE_BYTE_GRAY);
        for (int x=0;x<values.length;x++) image.getRaster().setSample(x,0,0,values[x]);
        File file=dir.resolve(name+".png").toFile();
        assertTrue(javax.imageio.ImageIO.write(image,"png",file));
        return file.toString();
    }

    private int masks(String tail) throws IOException {
        var stream=new PrintStream(log);
        return OpenCometCli.run(new String[]{"masks","--image",plane("intensity",10,10,30,30,0),
                "--comet",plane("comet",7,7,7,7,7),"--head",plane("head",7,7,0,0,0),
                "--tail",tail,"--out",dir.resolve("out").toString()},stream,stream);
    }

    @Test void labeledPngHasSameMoment() throws IOException {
        assertEquals(0,masks(plane("tail",0,0,7,7,7)));
        assertEquals("7",values()[0]);
        assertEquals("1.5",values()[17]);
    }
    @Test void duplicateHeadAsTailWarnsEvenWithMatchingTotals() throws IOException {
        var stream=new PrintStream(log);
        String head=plane("head",1,1,0,0);
        assertEquals(0,OpenCometCli.run(new String[]{"masks","--image",plane("signal",10,10,10,10),
                "--comet",plane("whole",1,1,1,1),"--head",head,"--tail",head,
                "--out",dir.resolve("out").toString()},stream,stream));
        assertTrue(read("WARNINGS.md").contains("Tail pixels differing from whole minus head = 4"));
        assertFalse(read("WARNINGS.md").contains("Independent ROI totals"));
        assertEquals("0.0",values()[17]);
    }
    @Test void maskSizeMismatch() throws IOException {
        assertEquals(2,masks(plane("tail",0,0,7)));
        assertTrue(read("WARNINGS.md").contains("dimensions"));
    }
    @Test void missingInput() throws IOException {
        assertEquals(3,run(null));
        assertTrue(read("WARNINGS.md").contains("SKIP3"));
    }
}
