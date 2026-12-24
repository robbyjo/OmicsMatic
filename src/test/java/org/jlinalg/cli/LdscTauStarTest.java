/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LdscTauStarTest {
    @TempDir Path root;
    static final String HEADER = "family\tfamily_size\ttrait\tannotation\tformat\tpath\tcolumn\tannot_chr\tm_chr\n";
    static final String COL = "peakL2_0";

    private String row(String trait, String label, double z) throws IOException {
        Path d = Files.createDirectory(root.resolve(trait+label));
        Files.writeString(d.resolve("tau-star.tsv"),
                "trait\tannotation\tblocks\tfrequency\tuniverse\trows\tsd_within_all\tobserved_h2\tchromosomes\tmin_per_chromosome\n"
                +trait+"\t"+COL+"\t200\tcommon\t400\t600\t0.25\t0.5\t22\t20\n");
        Files.writeString(d.resolve("overlap.tsv"),
                "annotation\tenrichment\tenrichment_se\tenrichment_p\n"+COL+"\t2\t0.3\t0.01\n");
        var lines = new StringBuilder("block\tstart\tend\t"+COL+"\tintercept\n");
        for (int j=0; j<200; j++)
            lines.append(j+1).append('\t').append(j).append('\t').append(j+1).append('\t')
                    .append((z+(j%2==0 ? -1 : 1)/Math.sqrt(199))/200).append("\t1\n");
        Files.writeString(d.resolve("deletes.tsv"),lines);
        return "cells\t4\t"+trait+"\t"+label+"\tnative\t"+trait+label+"\t"+COL+"\tNA\tNA\n";
    }

    private Path run(String input, int code) throws IOException {
        Files.writeString(root.resolve("models.tsv"), HEADER+input);
        Path out = root.resolve(UUID.randomUUID().toString());
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,LdscToolsCli.run(new String[]{"tau-star","--models",root.resolve("models.tsv").toString(),
                    "--out",out.toString(),"--no-config","--no-log"},stream,stream),log::toString);
        }
        if (code != 0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==2 ? "FAIL2" : "SKIP3"));
            assertFalse(Files.exists(out.resolve("tests.tsv")));
            assertFalse(Files.exists(out.resolve("families.tsv")));
        }
        return out;
    }

    private String grid() throws IOException {
        return row("A","X",1.8)+row("B","X",.1)+row("A","Y",-3)+row("B","Y",-.2);
    }

    @Test void figureAndSourceDecisionsCanDiffer() throws IOException {
        Path out = run(grid(),0);
        try (var data = AnalysisFileSupport.open(out.resolve("tests.tsv"),"trait","annotation","z","q_script","q_figure")) {
            var rows = data.getRecords();
            assertEquals(4,rows.size());
            var r = rows.get(0);
            assertEquals(1.8,Double.parseDouble(r.get("mean")),1e-12);
            assertEquals(1,Double.parseDouble(r.get("se")),1e-12);
            assertEquals(1.8,Double.parseDouble(r.get("z")),1e-12);
            assertEquals(.07186063822585158,Double.parseDouble(r.get("q_figure")),1e-12);
            assertEquals(.14372127645170316,Double.parseDouble(r.get("q_script")),1e-12);
            assertEquals("false",r.get("hit_script"));
            assertEquals("true",r.get("hit_figure"));
            assertEquals("NA",rows.get(2).get("q_script"));
            assertEquals("0.01",rows.get(2).get("enrichment_p"));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("DIFFERENT DECISIONS"));
    }

    @Test void noPositivePairsAndExtremeTails() throws IOException {
        var out = run(row("A","X",-42)+row("A","Y",0)+row("B","X",-2)+row("B","Y",-3),0);
        try (var tab = AnalysisFileSupport.open(out.resolve("tests.tsv"),"script_n","q_script","log_p_two")) {
            var rows = tab.getRecords();
            assertTrue(Double.parseDouble(rows.get(0).get("log_p_two")) < -880);
            for (var r : rows) {
                assertEquals("0",r.get("script_n"));
                assertEquals("NA",r.get("q_script"));
            }
        }
    }

    @Test void requireCompletePlannedGridAndUniquePaths() throws IOException {
        String x = grid();
        run(x.replace("cells\t4","cells\t5"),2);
        run(x.replace("\tBY\t","\tBX\t"),2);
        run(x.replace("\tB\tY\t","\tB\tZ\t"),2);
        run(x.replace("\tB\tY\t","\tB\tX\t"),2);
        run(x.replace(COL,"otherL2_0"),2);
        run(x.replace("native","invalid"),2);
        run(x.replace("NA\tNA","chr.@\tNA"),2);
    }

    @Test void missingOrTruncatedAndMisorderedDeletes() throws IOException {
        String x = grid();
        Path p = root.resolve("AX/deletes.tsv");
        String full = Files.readString(p);
        Files.writeString(p,full.replace("\n200\t199","\n190\t199"));
        run(x,2);
        Files.writeString(p,full.substring(0,full.indexOf("\n200\t199")+1));
        run(x,2);
        Files.delete(p);
        run(x,3);
    }

    @Test void rejectIncorrectStudyScaleAndBlockCount() throws IOException {
        String x = grid();
        Path p = root.resolve("AX/tau-star.tsv");
        String full = Files.readString(p);
        for (String bad : List.of(full.replace("common","all"),full.replace("\t200\t","\t50\t"),
                full.replace("\t22\t","\t21\t"),full.replace("0.5","-1"),full.replace("0.25","0"))) {
            Files.writeString(p,bad);
            run(x,2);
        }
    }

    @Test void stableCenteringOfNearConstantAnnotationsAndExplicitZeroes() throws IOException {
        var m = new LdscTauStatistics.Moments(2);
        int[] keep = {2,0};
        for (int i=0; i<4; i++) m.add(new double[]{i==2 ? 1 : 0, 10, 1e12+i*.125},keep);
        assertEquals(5*.125*.125,m.sumSquares(0),1e-15);
        assertEquals(.75,m.sumSquares(1),1e-15);
        assertThrows(IOException.class,()->LdscTauStatistics.study(new double[200],40,.1,.5));
        assertThrows(IOException.class,()->LdscTauStatistics.study(new double[199],40,.1,.5));
    }
}
