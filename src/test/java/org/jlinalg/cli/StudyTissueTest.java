/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyTissueTest {
    @TempDir Path tmp;
    Path dest;
    private int invoke(String op, String data, String... opts) throws IOException {
        Path input=tmp.resolve(UUID.randomUUID()+".tsv");
        if (data!=null) Files.writeString(input,data.replace('|','\t').replace(';','\n'));
        dest=tmp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of(op,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(List.of(opts));
        var log=new ByteArrayOutputStream();
        int status;
        try (var sink=new PrintStream(log)) {
            status=StudyStatsCli.run(args.toArray(String[]::new),sink,sink);
        }
        if (status!=0) {
            assertTrue(log.toString().contains(status==3 ? "SKIP3" : "FAIL2"),log.toString());
            assertFalse(Files.exists(dest.resolve("results.tsv")));
        }
        return status;
    }

    private double value(int row,int col) throws IOException {
        return Double.parseDouble(Files.readAllLines(dest.resolve("results.tsv")).get(row).split("\t")[col]);
    }

    private static final String RING = "image|region|x|y;i|r|0|0;i|r|2|0;i|r|2|2;i|r|0|2;";
    private static final String PTS = "image|cell|x|y;i|a|1|1;i|b|2|1;i|c|2|2;i|d|2.1|1;j|a|1|1;";
    private static final String[] REF = {"--reference","Control"};

    private String shape(String s) throws IOException {
        return Files.writeString(tmp.resolve("vertices.tsv"),s.replace('|','\t').replace(';','\n')).toString();
    }

    @Test void inclusiveBoundaryAndImageFilter() throws Exception {
        assertEquals(0,invoke("regions",PTS,"--polygons",shape(RING)));
        assertEquals(List.of("image\tregion\tcell\tcode","i\tr\ta\t1","i\tr\tb\t2","i\tr\tc\t3"),
                Files.readAllLines(dest.resolve("results.tsv")));
        assertEquals("i\tr\t4\t1\t1\t1\t3",Files.readAllLines(dest.resolve("counts.tsv")).get(1));
    }

    @Test void independentOverlapsAndCalibration() throws Exception {
        String second = RING.substring(RING.indexOf(';')+1).replace("|r|","|s|");
        assertEquals(0,invoke("regions",PTS,"--polygons",shape(RING+second),"--scale","0.5"));
        assertEquals(3,Files.readAllLines(dest.resolve("results.tsv")).size());
        assertEquals(3,value(1,3));
        assertEquals(3,value(2,3));
    }

    @Test void concaveAndClosedRing() throws Exception {
        String poly = "image|region|x|y;i|a|0|0;i|a|3|0;i|a|3|3;i|a|1|1;i|a|0|3;i|a|0|0;";
        assertEquals(0,invoke("regions","image|cell|x|y;i|a|1|2;i|b|1|0;i|c|2|2;",
                "--polygons",shape(poly)));
        assertEquals(List.of("image\tregion\tcell\tcode","i\ta\tb\t2","i\ta\tc\t2"),
                Files.readAllLines(dest.resolve("results.tsv")));
    }

    @Test void missingAndMalformedGeometry() throws Exception {
        assertEquals(3,invoke("regions",PTS,"--polygons",tmp.resolve("missing.tsv").toString()));
        assertEquals(2,invoke("regions",PTS,"--polygons",shape(RING),"--scale","0"));
        assertEquals(2,invoke("regions",PTS+"i|a|1|1;","--polygons",shape(RING)));
        assertEquals(2,invoke("regions",PTS,"--polygons",shape("image|region|x|y;i|a|0|0;")));
    }

    private String counts() {
        int[] values={0,1,2,0,5,0,3,1,2,8,10,18,0,0,4,2,9,12,1,3,8,12,4,9};
        var s = new StringBuilder("count|group|area;");
        for(int i=0; i<values.length; i++)
            s.append(values[i]).append(i<12 ? "|Control|" : "|Sample|").append(i%6+1).append(';');
        return s.toString();
    }

    @Test void compareToMass() throws Exception {
        assertEquals(0,invoke("nb-counts",counts(),REF));
        assertEquals(-0.407625428201044,value(1,1),1e-8);
        assertEquals(0.250152736278248,value(2,1),1e-8);
        assertEquals(1.40328444010376,value(3,1),1e-8);
        assertEquals(2.321187207101,value(2,5),1e-8);
        assertEquals(0,invoke("nb-counts",counts(),"--reference","Sample"));
        assertEquals(-0.250152736278248,value(2,1),1e-8);
    }

    @Test void invalidCountsAndDesign() throws Exception {
        assertEquals(3,invoke("nb-counts",null,REF));
        assertEquals(2,invoke("nb-counts",counts(),"--reference","Other"));
        assertEquals(2,invoke("nb-counts",counts()+"1.1|Control|2;",REF));
        assertEquals(2,invoke("nb-counts",counts()+"1|Control|0;",REF));
        assertEquals(2,invoke("nb-counts",counts().replaceAll("[1-6];","1;"),REF));
        assertEquals(2,invoke("nb-counts",counts().replaceAll("[0-9]+[|]Control","0|Control"),REF));
    }
}
