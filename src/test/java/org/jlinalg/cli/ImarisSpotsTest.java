/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ImarisSpotsTest {
    @TempDir Path dir;
    private int run(String command, String output, String... options) {
        var args = new ArrayList<>(List.of("imaris",command,"--out",dir.resolve(output).toString()));
        args.addAll(List.of(options));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void handlesSelfTiesAndSeparateFrames() throws IOException {
        Path p = dir.resolve("spots.tsv");
        Files.writeString(p,"image\ttime\tgroup\tid\tx\ty\tz\n"
            +"A\t1\tref\tr1\t0\t0\t0\nA\t1\tref\tr2\t0\t0\t0\n"
            +"A\t1\tquery\tq\t0\t3\t4\nA\t2\tref\tr1\t0\t0\t0\n"
            +"B\t1\tquery\tq\t0\t0\t0\n");
        assertEquals(0,run("nearest-spots","a","--spots",p.toString(),"--reference","ref"));
        var rows = Files.readAllLines(dir.resolve("a/nearest.tsv"));
        assertTrue(rows.get(1).endsWith("r2\t0.0\tmeasured"));
        assertTrue(rows.get(2).endsWith("r1\t0.0\tmeasured"));
        assertTrue(rows.get(3).endsWith("r1\t5.0\tmeasured"));
        assertTrue(rows.get(4).endsWith("NA\tno-eligible-reference"));
        assertTrue(rows.get(5).endsWith("NA\tno-eligible-reference"));
    }

    @Test void readsVendorCsvAndConvertsUnits() throws IOException {
        Path p = dir.resolve("positions.csv");
        Files.writeString(p,"sep=,\nPosition\nPosition X,Position Y,Position Z,Unit,Category,ID,Time\n"
                            +"0,0,0,nm,Spot,7,1\n1000,1000,1000,nm,Spot,8,1\n");
        Path manifest = dir.resolve("sets.tsv");
        Files.writeString(manifest,"image\tgroup\tfile\nimg\tred\tpositions.csv\n");
        assertEquals(0,run("nearest-spots","b","--sets",manifest.toString(),"--reference","red"));
        String[] row = Files.readAllLines(dir.resolve("b/nearest.tsv")).get(1).split("\t");
        assertEquals("8",row[5]); assertEquals(Math.sqrt(3),Double.parseDouble(row[6]),1e-14);
    }

    @Test void matchesExhaustiveThreeDimensionalSearch() throws IOException {
        var random = new Random(1424);
        double[][] pos = new double[293][3];
        var t = new StringBuilder("image\ttime\tgroup\tid\tx\ty\tz\n");
        for (int i=0;i<pos.length;i++) {
            t.append("brain\t1\t").append(i%3==0?"ref":"query").append("\t").append(i);
            for(int k=0;k<3;k++){pos[i][k]=random.nextDouble()*105; t.append("\t").append(pos[i][k]);}
            t.append("\n");
        }
        Path p=Files.writeString(dir.resolve("data.tsv"),t);
        assertEquals(0,run("nearest-spots","all","--spots",p.toString(),"--reference","ref"));
        var rows=Files.readAllLines(dir.resolve("all/nearest.tsv"));
        for (int i=0;i<pos.length;i++) {
            double best=Double.POSITIVE_INFINITY; int nearest=-1;
            for(int j=0;j<pos.length;j+=3){
                if(j==i)continue;
                double d=0;
                for(int k=0;k<3;k++)d+=Math.pow(pos[i][k]-pos[j][k],2);
                if(d<best){nearest=j;best=d;}
            }
            String[] row=rows.get(i+1).split("\t");
            assertEquals(nearest,Integer.parseInt(row[5]));assertEquals(Math.sqrt(best),Double.parseDouble(row[6]),1e-12);
        }
    }

    @Test void reportsOrdinaryAnovaAndMissingDistances() throws IOException {
        Path p=Files.writeString(dir.resolve("d.tsv"),"group\tdistance_um\nA\t1\nA\t2\nA\t3\nA\tNA\nB\t3\nB\t4\nB\t5\n");
        assertEquals(0,run("summarize-distances","s","--input",p.toString(),"--anova","true"));
        assertTrue(Files.readAllLines(dir.resolve("s/summary.tsv")).get(1).startsWith("A\t3\t1\t2.0\t1.0"));
        var vals=Files.readAllLines(dir.resolve("s/anova.tsv")).get(1).split("\t");
        assertEquals(6,Double.parseDouble(vals[6]),1e-14);
        assertEquals(0.0704839969102,Double.parseDouble(vals[7]),1e-12);
    }

    @Test void rejectsDuplicateIdsAndSkipsMissingFile() throws IOException {
        Path p=Files.writeString(dir.resolve("dup.tsv"),"image\ttime\tgroup\tid\tx\ty\tz\nA\t1\tR\t1\t1\t2\t3\nA\t1\tR\t1\t4\t5\t6\n");
        assertEquals(2,run("nearest-spots","bad","--spots",p.toString(),"--reference","R"));
        assertEquals(3,run("nearest-spots","skip","--spots",dir.resolve("missing").toString(),"--reference","R"));
        assertFalse(Files.exists(dir.resolve("bad/nearest.tsv")));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
    }

    @Test void preservesSignedMeasurements() throws IOException {
        Path p=Files.writeString(dir.resolve("signed.tsv"),"group\tdistance_um\nE\t-1.25\nE\t0.25\n");
        assertEquals(0,run("summarize-distances","signed","--input",p.toString()));
        var fields=Files.readAllLines(dir.resolve("signed/summary.tsv")).get(1).split("\t");
        assertEquals(-0.5,Double.parseDouble(fields[3]));
        assertEquals(-1.25,Double.parseDouble(fields[5]));
        assertTrue(Files.readString(dir.resolve("signed/WARNINGS.md")).contains("below zero"));
    }
}
