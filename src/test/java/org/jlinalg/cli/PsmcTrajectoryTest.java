/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PsmcTrajectoryTest {
    @TempDir Path root;

    private static String round(int index, String ri, String theta) {
        return "RD " + index + "\nRI " + ri + "\nTR " + theta + " 0.02\nDT 0.25\n"
                + "RS 0 0.0 1 13 0.1 0.2\nRS 1 0.3 2 20 0.2 0.3\nRS 2 3.0 2 10 0.3 0.1\n"
                + "PA 1+2 0.080000009 0.020000006 3 1.0001 2.0003\n//\n";
    }

    private int run(String op, String name, Path source, String... flags) {
        var args = new ArrayList<>(List.of(op,"--input",source.toString(),"--out",root.resolve(name).toString(),
                "--mu","0.000001","--generation-years","20"));
        args.addAll(List.of(flags));
        return PsmcTrajectory.run(args.toArray(String[]::new),System.out,System.err);
    }

    private String[] fields(String result, int line) throws Exception {
        return Files.readAllLines(root.resolve(result)).get(line).split("\t");
    }

    @Test void scalesRsOffsetAndSkipAndOmitsEntireLastGroupOnlyFromPlot() throws Exception {
        Path input = Files.writeString(root.resolve("fit"),"MM n_iterations:25, skip:2,\n" + round(20,"0.0002","0.08"));
        assertEquals(0,run("trajectory","a",input,"--false-negative","0.5"));
        var start = fields("a/trajectory.tsv",1);
        assertEquals(200,Double.parseDouble(start[10]),1e-12);
        assertEquals(2000,Double.parseDouble(start[8]),1e-10);
        assertEquals("Inf",fields("a/trajectory.tsv",3)[9]);
        assertEquals(2,Files.readAllLines(root.resolve("a/plot.tsv")).size());
        assertEquals("13.0",fields("a/plot.tsv",1)[2]);
        assertEquals(0,run("trajectory","b",input,"--include-last-group","true"));
        assertEquals(4,Files.readAllLines(root.resolve("b/plot.tsv")).size());
    }

    @Test void bestRiSelectsFirstFiniteMinimumAtOrAfterCutoff() throws Exception {
        Path source = Files.writeString(root.resolve("fits"),round(0,"inf","0.09")+round(4,"0.001","0.01")
                +round(5,"0.2","0.05")+round(6,"0.1","0.06")+round(7,"0.1","0.07"));
        assertEquals(0,run("trajectory","best",source,"--iteration","0","--min-iteration","5"));
        assertEquals("6",fields("best/summary.tsv",1)[0]);
        assertEquals(2,run("trajectory","unavailable",source,"--iteration","8"));
        assertFalse(Files.exists(root.resolve("unavailable/trajectory.tsv")));
    }

    @Test void reconstructsGroupedPaAtItsOwnPrecisionAndIgnoresDtAsUpstream() throws Exception {
        Path fit = Files.writeString(root.resolve("fit"),round(20,"0.1","0.08"));
        Path par = Files.writeString(root.resolve("par"),"1+2 0.080000009 0.020000006 3 1.0001 2.0003\n");
        assertEquals(0,run("history","p",par));
        assertEquals(0,run("history","r",fit));
        assertEquals(Files.readString(root.resolve("p/history.tsv")),Files.readString(root.resolve("r/history.tsv")));
        assertEquals(0,Double.parseDouble(fields("r/history.tsv",1)[6]));
        assertEquals(0.1*(Math.sqrt(31)-1),Double.parseDouble(fields("r/history.tsv",2)[3]),1e-15);
        assertEquals("Inf",fields("r/history.tsv",2)[9]);
        assertTrue(Files.readString(root.resolve("p/history.txt")).startsWith("T 0.080000009\nR 0.020000006\nN 2\nH "));
    }

    @Test void malformedPartialAndUnavailableFitsReturnAtomicDiagnostics() throws Exception {
        Path fit = Files.writeString(root.resolve("incomplete"),round(20,"0.1","0.08").replace("//\n",""));
        assertEquals(2,run("trajectory","partial",fit));
        assertFalse(Files.exists(root.resolve("partial/plot.tsv")));
        Path bad = Files.writeString(root.resolve("bad"),round(20,"0.1","0.08").replace("RS 2 3.0","RS 2 0.1"));
        assertEquals(2,run("trajectory","bad-grid",bad));
        assertEquals(3,run("history","missing",root.resolve("absent")));
    }

    @Test void singlePopulationScrmIncludesImplicitInitialEpochAndOptionalSampleAge() throws Exception {
        Path source = Files.writeString(root.resolve("cmd"),"scrm 2 1 -SC abs -p 10 -t 0.04 -r 0.01 100 -en 0.25 1 3 -en 0.5 1 2\n");
        assertEquals(0,run("scrm-history","s",source,"--sample-age-years","45000"));
        var first = fields("s/history.tsv",1);
        assertEquals(100,Double.parseDouble(first[10]),1e-12);
        assertEquals(45000,Double.parseDouble(first[8]),1e-12);
        var mid = fields("s/history.tsv",2);
        assertEquals(100,Double.parseDouble(mid[4]),1e-12);
        assertEquals(47000,Double.parseDouble(mid[8]),1e-12);
        assertEquals(300,Double.parseDouble(mid[10]),1e-12);
        assertEquals("Inf",fields("s/history.tsv",3)[9]);
    }

    @Test void scrmRejectsUnrepresentedPopulationChangesAndUnorderedBoundaries() throws Exception {
        String pre = "scrm 2 1 -t 2 -r 1 100 ";
        Path f = Files.writeString(root.resolve("cmd"),pre+"-en 1 1 2 -ej 2 2 1");
        assertEquals(2,run("scrm-history","migration",f));
        Files.writeString(f,pre+"-en 1 1 2 -en 0.5 1 4");
        assertEquals(2,run("scrm-history","reverse",f));
        Files.writeString(f,pre+"-en 0 1 4 -en 0.1 1 3");
        assertEquals(0,run("scrm-history","present",f));
        assertEquals("4.0",fields("present/history.tsv",1)[3]);
        assertEquals(3,Files.readAllLines(root.resolve("present/history.tsv")).size());
    }
}
