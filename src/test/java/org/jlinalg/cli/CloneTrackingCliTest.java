/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class CloneTrackingCliTest {
    @TempDir Path dir;
    static final String T="event D.fraction D.se R.fraction R.se\n";
    static final String M="marker nonsynonymous intronic reviewed vaf\n";
    static final String C="cell a b\nx 1 2\ny 0 0\nz 2 1\nk NA 1\n";
    static final String S="sample event quality max_population_af normal_present alt_count vaf coding splice_distance\n";
    private Path run(int code,String mode,String data,String... flags) throws IOException {
        Path input=dir.resolve("input.tsv"),out=dir.resolve("out");
        if (data!=null) Files.writeString(input,data.replace(' ','\t'));
        var args=new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(flags));
        var buf=new ByteArrayOutputStream();
        try (var s=new PrintStream(buf)) {
            assertEquals(code,CloneTrackingCli.run(args.toArray(String[]::new),s,s),buf::toString);
        }
        if (code!=0) {
            assertTrue(buf.toString().contains(code==3?"SKIP3":"FAIL2"));
            for (String f:List.of("members.tsv","clusters.tsv","profiles.tsv","screen.tsv","markers.tsv"))
                assertFalse(Files.exists(out.resolve(f)));
        }
        return out;
    }
    Path cells(int code,String calls,String markers,String mode) throws IOException {
        Path file=Files.writeString(dir.resolve("markers"),(M+markers).replace(' ','\t'));
        return run(code,"cells",calls,"--markers",file.toString(),"--filter",mode);
    }
    @Test void missing() throws IOException {run(3,"track",null);}
    @Test void pooledEstimate() throws IOException {
        Path out=run(0,"track",T+"a 0.5 .1 .7 .10\nb .6 .2 .72 .10\n");
        var x=Files.readAllLines(out.resolve("trajectories.tsv"));
        assertEquals(3,x.size());
        assertEquals(0.52,Double.parseDouble(x.get(1).split("\t")[2]),1e-12);
        assertEquals(1/Math.sqrt(125),Double.parseDouble(x.get(1).split("\t")[3]),1e-12);
        assertEquals(0.71,Double.parseDouble(x.get(2).split("\t")[2]),1e-12);
    }
    @Test void nested() throws IOException {
        Path out=run(0,"track",T+"a .9 .02 .8 .02\nb .1 .02 .4 .02\n");
        var rows=Files.readAllLines(out.resolve("clusters.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("1\tNA\t1\t"));
        assertTrue(rows.get(2).startsWith("2\t1\t1\t"));
    }
    @Test void crossingTrajectories() throws IOException {
        Path out=run(0,"track",T+"a .9 .02 .1 .02\nb .2 .02 .7 .02\n");
        assertTrue(Files.readAllLines(out.resolve("clusters.tsv")).subList(1,3).stream().allMatch(x->x.contains("\tNA\t")));
    }
    @Test void inconsistentSiblingsAreRetained() throws IOException {
        Path out=run(0,"track",T+"root .8 .01 .8 .01\na .4 .01 .7 .01\nb .7 .01 .4 .01\n");
        assertEquals(4,Files.readAllLines(out.resolve("clusters.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("violate"));
    }
    @Test void identical() throws IOException {
        Path out=run(0,"track",T+"a 0 .05 1 .05\nb 0 .05 1 .05\n");
        assertEquals(2,Files.readAllLines(out.resolve("clusters.tsv")).size());
    }
    @Test void tinyCutoff() throws IOException {
        Path out=run(0,"track",T+"a .5 .1 .7 .1\nb .6 .1 .7 .1\n","--cutoff","0.1");
        assertEquals(3,Files.readAllLines(out.resolve("clusters.tsv")).size());
    }
    @Test void missingCallsExcluded() throws IOException {
        Path out=cells(0,C,"a 1 0 1 .1\nb 1 0 1 .1\n","both");
        var x=Files.readAllLines(out.resolve("profiles.tsv"));
        assertEquals(3,x.size());
        assertTrue(x.get(1).startsWith("00\t1\t3\t4\t"));
        assertTrue(x.get(2).startsWith("11\t2\t3\t4\t"));
    }
    @Test void thresholdsAtEquality() throws IOException {
        Path out=cells(0,C.replace("z 2","z NA"),"a 1 0 1 .01\nb 1 0 1 .1\n","either");
        assertTrue(Files.readString(out.resolve("markers.tsv")).contains("a\t2\t4\t0.01\tfalse\tfalse\tkeep\t1"));
    }
    @Test void nonePass() throws IOException {
        Path out=cells(0,C,"a 1 1 1 .8\nb 1 0 0 .6\n","both");
        assertEquals(1,Files.readAllLines(out.resolve("profiles.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No marker passed"));
    }
    @Test void markerMismatch() throws IOException {cells(2,C,"a 1 0 1 .1\n","both");}
    @Test void repeatedCell() throws IOException {cells(2,C+"x 1 1\n","a 1 0 1 .1\nb 1 0 1 .1\n","both");}
    @Test void screenEquality() throws IOException {
        var x=run(0,"screen",S+"D a 100 .000099 0 4 .02 0 3\nR a 100 .0001 0 4 .02 1 NA\n");
        assertEquals(List.of("sample\tevent\tdecision","D\ta\tpass","R\ta\tpopulation"),
                Files.readAllLines(x.resolve("screen.tsv")));
    }
    @Test void duplicatePair() throws IOException {
        run(2,"screen",S+"D a 100 .000099 0 4 .02 0 3\nD a 100 .0001 0 4 .02 1 NA\n");
    }
    @ParameterizedTest
    @ValueSource(strings={"a 0 0 0 .01","a -1 .1 0 .1","a 1 .1 1.1 .2","a 1 .1 1 NaN","a 1 .1 1",
            "a .3 .1 1 .2\na .3 .1 1 .2","a NA .1 1 .2"})
    void badEstimate(String row) throws IOException { run(2,"track",T+row+"\n"); }
}
