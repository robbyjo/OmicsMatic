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

final class PathwayGroupsCliTest {
    @TempDir Path dir;
    static final String HEADER="group\tgene\tselected\n";
    static final String INPUT=HEADER+"A\tx\t1\nA\ty\t1\nA\tz\t1\nA\tw\t0\n";
    static final String GMT="One\tref\tx\ty\tz\nTwo\t\tx\ty\nOther\t\tq\n";
    private Path run(int expected,String input,String gmt,String... args) throws IOException {
        Path f=dir.resolve("measured.tsv"),g=dir.resolve("sets.gmt"),out=dir.resolve("result");
        if (input!=null) Files.writeString(f,input);
        if (gmt!=null) Files.writeString(g,gmt);
        var command=new ArrayList<>(List.of("enrich","--input",f.toString(),"--gmt",g.toString(),
                    "--profile","hits","--out",out.toString()));
        command.addAll(Arrays.asList(args));
        ByteArrayOutputStream log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(expected,PathwayGroupsCli.run(command.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected!=0) {
            assertTrue(log.toString().contains(expected==3?"SKIP3":"FAIL2"));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
            assertFalse(Files.exists(out.resolve("terms.tsv")));
        }
        return out;
    }

    @Test void rightTailAndAllMeasuredBackground() throws IOException {
        var out=run(0,INPUT,GMT,"--min-fold","1","--min-overlap","2","--max-p","0.5");
        var lines=Files.readAllLines(out.resolve("terms.tsv"));
        assertEquals(4,lines.size());
        var first=lines.get(1).split("\t");
        assertEquals(4.0/3.0,Double.parseDouble(first[5]),1e-14);
        assertEquals(.25,Double.parseDouble(first[6]),1e-14);
        assertEquals(.75,Double.parseDouble(first[7]),1e-14);
        assertEquals(.75,Double.parseDouble(first[8]),1e-14);
        assertEquals("x|y|z",first[11]);
        assertEquals(.5,Double.parseDouble(lines.get(2).split("\t")[6]),1e-14);
        assertTrue(lines.get(3).contains("\t0\t0\t0.0\t1.0\t1.0\tNA\tNA\tNA"));
    }

    @Test void separateGroupsAndEmptySelection() throws IOException {
        var out=run(0,INPUT+"B\tx\t0\n",GMT,"--max-size","2");
        assertEquals(List.of("A\thits\t4\t3\t2\t0\t0","B\thits\t1\t0\t2\t0\t0"),
                Files.readAllLines(out.resolve("summary.tsv")).subList(1,3));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No retained sets"));
    }

    @Test void sizeCutPrecedesIntersection() throws IOException {
        var out=run(0,INPUT,GMT+"Beyond\t\tx\ty\tz\tabsent\n","--max-size","3");
        assertFalse(Files.readString(out.resolve("terms.tsv")).contains("Beyond"));
    }

    @Test void adjustedTiesAndFullFamily() {
        assertArrayEquals(new double[]{.03,.03,.08,1},PathwayGroupsCli.adjust(new double[]{.01,.01,.04,.95},6),1e-14);
        assertThrows(IllegalArgumentException.class,()->PathwayGroupsCli.adjust(new double[]{0},0));
    }

    @Test void directionsAndExactCutoffs() throws IOException {
        assertEquals("excluded",PathwayGroupsCli.select("geomx",2,.05));
        assertEquals("positive",PathwayGroupsCli.select("geomx",.5,.049));
        assertEquals("excluded",PathwayGroupsCli.select("geomx-display",.5,.049));
        assertEquals("excluded",PathwayGroupsCli.select("bulk",-.5,.049));
        assertEquals("negative",PathwayGroupsCli.select("bulk",-.51,.049));
        assertThrows(IOException.class,()->PathwayGroupsCli.select("geomx",0,.01));
        assertThrows(IOException.class,()->PathwayGroupsCli.select("bulk",-1,-.01));
        assertThrows(IOException.class,()->PathwayGroupsCli.select("geomx",1,Double.NaN));
    }

    @Test void bulkRequiresAdjustedProbabilities() throws IOException {
        var f=Files.writeString(dir.resolve("bulk"),"group\tgene\tlog2_fc\tpadj\nT\tx\t1\t0.02\n");
        assertEquals("positive",PathwayGroupsCli.read(f,"bulk").get("T").get(0).choice());
        assertThrows(IOException.class,()->PathwayGroupsCli.read(f,"geomx"));
    }

    @Test void jointMembershipAndRepresentativeTieBreak() throws IOException {
        var out=run(0,INPUT,GMT+"Alpha\t\tx\ty\tz\n","--min-fold","1","--max-p","1");
        assertTrue(Files.readAllLines(out.resolve("groups.tsv")).get(1).startsWith("A\thits\t1\tAlpha\t2\t"));
    }

    @Test void averageLinkageAvoidsChaining() throws IOException {
        var tests=new ArrayList<PathwayGroupsCli.Test>();
        for (long mask:new long[]{15,31,62,128,256})
            tests.add(new PathwayGroupsCli.Test(null,0,BitSet.valueOf(new long[]{mask}),0,0,true));
        assertArrayEquals(new int[]{1,1,2,3,4},PathwayGroupsCli.clusters(tests,10,.72));
    }

    @ParameterizedTest @ValueSource(strings={"","noheader","B\t \t1","A\tx\t1","C\ty\tY","D\tz\t1\textra"})
    void malformedInput(String suffix) throws IOException {run(2,INPUT+suffix+"\n",GMT);}
    @ParameterizedTest @ValueSource(strings={"","\tref\tz","One\t","Two\t\tx\tx","D\t\t","D\t\tx\nD\t\ty"})
    void malformedLibrary(String gmt) throws IOException {run(2,INPUT,gmt);}
    @Test void absentInput() throws IOException {run(3,null,GMT);}
    @Test void absentLibrary() throws IOException {run(3,INPUT,null);}
    @Test void invalidSimilarity() throws IOException {run(2,INPUT,GMT,"--similarity","1.1");}
    @Test void invalidFold() throws IOException {run(2,INPUT,GMT,"--min-fold","-0.01");}
}
