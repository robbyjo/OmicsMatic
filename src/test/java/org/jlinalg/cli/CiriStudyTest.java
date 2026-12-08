/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class CiriStudyTest {
    @TempDir Path dir;
    private Path write(String name,String body)throws IOException{return Files.writeString(dir.resolve(name),body);}
    private int run(String out,String... args) {
        var opts=new ArrayList<>(List.of(args));opts.add("--out");opts.add(dir.resolve(out).toString());
        return CiriStudy.run("cohort-overlap",opts.toArray(String[]::new),System.out,System.err);
    }
    @Test void exclusiveCountsHaveDifferentAllAndSubsetDenominators() throws Exception {
        var data=write("sets","A\tB\tC\tcount\n1\t0\t0\t4\n1\t0\t1\t3\n0\t1\t0\t2\n1\t1\t1\t1\n");
        assertEquals(0,run("out","--intersections",data.toString(),"--cohorts","A,C"));
        var rows=Files.readAllLines(dir.resolve("out/summary.tsv"));
        assertEquals("all\tA,B,C\t10\t4",rows.get(1));
        assertEquals("selected\tA,C\t8\t4",rows.get(2));
        assertTrue(Files.readString(dir.resolve("out/cohort-totals.tsv")).contains("B\tNA\t3"));
    }
    @Test void completeAssayedDenominatorAndPrevalenceBoundary() throws Exception {
        var manifest=write("samples","sample\tcohort\na\tA\nb\tA\nc\tA\nd\tA\ne\tA\nf\tB\n").toString();
        var det=write("positive","sample\tcirc_id\na\tx\na\tx\nf\tx\na\ty\nb\ty\n").toString();
        assertEquals(0,run("ge","--samples",manifest,"--detections",det));
        assertEquals(0,run("gt","--samples",manifest,"--detections",det,"--prevalence-rule","gt"));
        assertTrue(Files.readString(dir.resolve("ge/summary.tsv")).contains("all\tA,B\t2\t1"));
        assertTrue(Files.readString(dir.resolve("gt/summary.tsv")).contains("all\tA,B\t2\t0"));
        assertTrue(Files.readString(dir.resolve("gt/cohort-totals.tsv")).contains("A\t5\t1"));
    }
    @Test void invalidAndMixedDenominatorsFail() throws Exception {
        var p=write("p","A\tcount\n0\t3\n").toString();
        assertNotEquals(0,run("bad","--intersections",p));
        assertNotEquals(0,run("mixed","--intersections",p,"--prevalence","0.5"));
        var s=write("s","sample\tcohort\na\tX\n").toString();
        var d=write("d","sample\tcirc_id\nunknown\tg\n").toString();
        assertNotEquals(0,run("outside","--samples",s,"--detections",d));
    }
}
