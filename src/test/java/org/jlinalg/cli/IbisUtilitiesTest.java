/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IbisUtilitiesTest {
    @TempDir Path dir;
    private String diagnostic;
    private Path write(String name, String value) throws IOException {
        return Files.writeString(dir.resolve(name), value);
    }
    private int run(String operation, String dest, String... options) {
        var args = new ArrayList<>(List.of("ibis", operation, "--out", dir.resolve(dest).toString(), "--no-config"));
        args.addAll(List.of(options));
        var err = new ByteArrayOutputStream();
        int result = JLinAlgCli.run(args.toArray(String[]::new), new PrintStream(OutputStream.nullOutputStream()), new PrintStream(err));
        diagnostic = err.toString(java.nio.charset.StandardCharsets.UTF_8);
        return result;
    }
    @Test void interpolatesDuplicatesAndReportsOmittedMarkerCoordinates() throws Exception {
        var map = write("ref", "chr bp rate cm\nchr1 100 0 2\nchr1 100 0 4\nchr1 200 0 10\n");
        var bim = write("in.bim", "1 zero 0 0 A C\n1 early 0 50 A C\n1 equal 0 100 C G\n1 interp 0 150 A C\n1 late 0 210 A G\n");
        assertEquals(0,run("add-map","mapped","--map",map.toString(),"--markers",bim.toString()),diagnostic);
        assertEquals(List.of("1\tzero\t0.0\t0\tA\tC","1\tearly\t0.0\t0\tA\tC","1\tequal\t0.02\t100\tC\tG",
                "1\tinterp\t0.07\t150\tA\tC","1\tlate\t0.0\t0\tA\tG"),Files.readAllLines(dir.resolve("mapped/mapped.bim")));
        assertEquals(3,Files.readAllLines(dir.resolve("mapped/outside-map.tsv")).size());
        assertTrue(diagnostic.contains("2 marker(s)"));
        assertEquals(2,run("add-map","mapped","--map",map.toString(),"--markers",bim.toString()));
        var bad = write("bad.map","chr1 test 0 100\n");
        assertEquals(2,run("add-map","b","--map",map.toString(),"--markers",bad.toString()));
        assertFalse(Files.exists(dir.resolve("b/mapped.map")));
    }

    @Test void calculatesMapLengthWithHistoricalAndExplicitScales() throws Exception {
        write("a.map","1 p 0 0\n1 a 3 3\n1 b 9 10\n");
        write("b.map","2 c 10 1\n2 d 11.5 9\n");
        var paths = write("paths","a.map\nb.map\n");
        assertEquals(0,run("map-length","auto","--marker-list",paths.toString()),diagnostic);
        assertEquals("750.0000\t150.0000\t2",Files.readAllLines(dir.resolve("auto/map-length.tsv")).get(1));
        assertTrue(diagnostic.contains("below 100"));
        assertEquals(0,run("map-length","cm","--marker-list",paths.toString(),"--unit","cm"),diagnostic);
        assertEquals("7.5000\t1.5000\t2",Files.readAllLines(dir.resolve("cm/map-length.tsv")).get(1));
        assertEquals(3,run("map-length","missing","--markers",dir.resolve("absent").toString()));
    }

    @Test void coefficientsUseFamOrderAndOriginalTextLengths() throws Exception {
        var fam = write("data.fam","f B 0 0 0 -9\nf A 0 0 0 -9\n");
        String a="f:B f:A 22 10 200 IBD1 0 10 8 20 -1 -1\n", b="f:B f:A 22 10 200 IBD2 0 11 1 10 0 0\n";
        var p = write("s.seg",a+b);
        assertEquals(0,run("coefficients","coef","--fam",fam.toString(),"--segments",p.toString(),"--map-length-cm","128"),diagnostic);
        assertEquals("f:B\tf:A\t0.020911\t0.007812\t2\t5", Files.readAllLines(dir.resolve("coef/coefficients.tsv")).get(1));
        assertEquals(8,IbisCoefficients.degree(.002762136f));
        assertEquals(-1,IbisCoefficients.degree(Math.nextDown(.002762136f)));
        var invalid = write("invalid.seg",a.replace("f:B f:A","f:A f:B"));
        assertEquals(2,run("coefficients","bad","--fam",fam.toString(),"--segments",invalid.toString(),"--map-length-cm","128"));
        assertFalse(Files.exists(dir.resolve("bad/coefficients.tsv")));
    }

    @Test void literalColonInSampleIdsCanBeReadWithExplicitMode() throws Exception {
        var fam = write("colon.fam","F B:2 0 0 0 -9\nF A:3 0 0 0 -9\n");
        var seg = write("colon.seg","B:2 A:3 1 10 100 IBD1 0 8 8 30 0 0\n");
        assertEquals(2,run("coefficients","autoids","--fam",fam.toString(),"--segments",seg.toString(),"--map-length-cm","100"));
        assertEquals(0,run("coefficients","literal","--fam",fam.toString(),"--segments",seg.toString(),
                "--map-length-cm","100","--id-mode","iid"),diagnostic);
        assertTrue(Files.readAllLines(dir.resolve("literal/coefficients.tsv")).get(1).startsWith("B:2\tA:3\t"));
    }

    @Test void warnsOnDisjointSampleKeysAndRecoversBothDirectionsUsingFam() throws Exception {
        var fam = write("ped.fam", "F X 0 0 0 -9\nG Y 0 0 0 -9\nH X 0 0 0 -9\n");
        var ref = write("ref.txt", "iid1 iid2 chromosome start_cm end_cm\nF:X G:Y 3 10 20\n");
        var obs = write("calls.txt", "iid1 iid2 chromosome start_cm end_cm\nY F:X 3 10 20\n");
        assertEquals(0,run("evaluate","unmatched","--truth",ref.toString(),"--calls",obs.toString()),diagnostic);
        assertTrue(diagnostic.contains("Zero common sample-pair") && diagnostic.contains("--fam"));
        assertEquals(0,run("evaluate","matched","--truth",ref.toString(),"--calls",obs.toString(),"--fam",fam.toString()),diagnostic);
        assertFalse(diagnostic.contains("Zero common"));
        var rows=Files.readAllLines(dir.resolve("matched/metrics.tsv"));
        assertTrue(rows.get(3).contains("[8,12)\t1\t1\t1.0"));
        assertTrue(rows.get(7).contains("[8,12)\t1\t1\t1.0"));
        var ambiguous=write("ambiguous.txt","iid1 iid2 chromosome start_cm end_cm\nX Y 3 10 20\n");
        assertEquals(2,run("evaluate","ambiguous","--truth",ref.toString(),"--calls",ambiguous.toString(),"--fam",fam.toString()));
        assertTrue(diagnostic.contains("Ambiguous sample label X"));
        assertFalse(Files.exists(dir.resolve("ambiguous/metrics.tsv")));
    }

    @Test void overlapUsesDirectionalDenominatorsAndAnySizeCounterpart() throws Exception {
        String header = "iid1 iid2 chromosome start_cm end_cm\n";
        var truth = write("truth.tsv",header+"B A 1 10 18\nA C 1 0 12\nA B 2 10 16\n");
        var obs = write("obs.tsv",header+"A B 1 10 14\nA B 1 15 18\nC A 1 6 18\nB A 1 10 14\n");
        assertEquals(0,run("evaluate","compare","--truth",truth.toString(),"--calls",obs.toString()),diagnostic);
        var rows = Files.readAllLines(dir.resolve("compare/matches.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).endsWith("2\t4.0\t0.5\ttrue")); // first tied row is the sub-5-cM call
        assertTrue(rows.get(3).endsWith("\t\t0.0\t0.0\tfalse"));
        var metrics = Files.readAllLines(dir.resolve("compare/metrics.tsv"));
        assertEquals("recall\t[8,12)\t1\t1\t1.0\t8.0\t8.0\t1.0",metrics.get(3));
        assertEquals("precision\t[5,6)\t0\t0\tNA\t0.0\t0.0\tNA",metrics.get(5));
        assertTrue(metrics.get(8).contains("[12,inf)\t1\t1"));
    }
}
