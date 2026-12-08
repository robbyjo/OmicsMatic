/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HaprohSegmentsTest {
    @TempDir Path stage;

    @Test void strictPosteriorAndGeneticLengthDecidePhysicalColumnShape() {
        var defaults = HaprohSegments.Settings.defaults();
        var a = HaprohSegments.call(new double[]{.001,.001},new double[]{0,.05},new long[]{1,2},"sample","1",defaults);
        assertTrue(a.blocks().isEmpty());
        assertFalse(a.physicalColumns());
        var b = HaprohSegments.call(new double[]{0,0},new double[]{0,.04},new long[]{1,2},"sample","1",defaults);
        assertTrue(b.blocks().isEmpty());
        assertTrue(b.physicalColumns());
        var c = HaprohSegments.call(new double[]{0,0},new double[]{0,Math.nextUp(.04)},new long[]{1,2},"sample","1",defaults);
        assertEquals(1,c.blocks().size());
    }

    @Test void extendsMarkerEdgesBeforeMergingButKeepsOriginalPhysicalEndpoints() {
        var settings = new HaprohSegments.Settings(.999,.02,.04,.005,.02,.04,1);
        var call = HaprohSegments.call(new double[]{1,0,0,1,0,0,1},new double[]{0,.01,.04,.05,.06,.12,.13},
                new long[]{1,2,3,4,5,6,7},"I","1",settings);
        assertEquals(List.of(new HaprohSegments.Block(0,7,0,.13,7,.13,"I","1",2L,6L)), call.blocks());
    }

    @Test void mergesIgnoreExactGapAndNeverJoinDifferentChromosomes() {
        var a = block(0,.0625,"1",625);
        var b = block(.078125,.109375,"1",312);
        assertEquals(2,HaprohSegments.merge(List.of(a,b),.015625,.03125,.0625,true).size());
        assertEquals(1,HaprohSegments.merge(List.of(a,b),Math.nextUp(.015625),.03125,.0625,true).size());
        assertEquals(2,HaprohSegments.merge(List.of(a,block(.064,.144,"2",800)),.02,0,0,true).size());
    }

    @Test void cohortIncludesZeroIndividualsAndFiltersEqualDensityAndLength() throws Exception {
        String common = "Start,End,StartM,EndM,length,lengthM,iid,ch\n";
        Files.writeString(stage.resolve("a.csv"),common+
                "1,401,0,0.04,400,0.04,A,1\n401,1201,0.2,0.28,800,0.08,A,1\n1201,2802,0.4,0.56,1601,0.16,A,1\n");
        Files.writeString(stage.resolve("b.csv"),common);
        Path roster = stage.resolve("cohort.tsv"), dir = stage.resolve("out");
        Files.writeString(roster,"iid\tpop\tpath\tcovered_snps\nA\tP\ta.csv\t400001\nB\tP\tb.csv\t400000\n");
        assertEquals(0,HaprohPostCli.run("summarize",new String[]{"--manifest",roster.toString(),"--out",dir.toString()},System.out,System.err));
        var rows=Files.readAllLines(dir.resolve("summary.csv"));
        assertEquals("16.0,A,P,16.0,1,16.0,1,16.0,1,0.0,0",rows.get(1));
        assertEquals("0.0,B,P,0.0,0,0.0,0,0.0,0,0.0,0",rows.get(2));
        assertTrue(Files.readString(dir.resolve("population-summary.tsv")).contains("P\t2\t8.0\t8.0\t8.0\t0.0"));
        assertTrue(Files.readString(dir.resolve("p071-coverage.tsv")).contains("400000\tlow"));
        assertTrue(Files.readString(dir.resolve("length-bins.tsv")).contains("A\tP\t12\t20\t1\t16.0"));
    }

    @Test void absentInputLeavesRecoverableSkipAndNoPartialCalls() throws Exception {
        Path dir = stage.resolve("missing");
        assertEquals(3,HaprohPostCli.run("summarize",new String[]{"--manifest",stage.resolve("absent.tsv").toString(),
                "--out",dir.toString()},System.out,System.err));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("summary.csv")));
    }

    @Test void profileUsesSourceExactLowerEdgeAndIncludesEmptyIndividuals() {
        var input = List.of(new double[]{4,4.05,4.1,4.15,20,21},new double[0]);
        var m = HaprohPopulationSize.model(input,4,20);
        assertEquals(2,m.counts()[0]);
        assertEquals(2,m.counts()[m.counts().length-1]);
        assertEquals(5,java.util.Arrays.stream(m.counts()).sum());
        var empty = HaprohPopulationSize.model(List.of(new double[0]),4,20);
        var single = HaprohPopulationSize.model(List.of(input.get(0)),4,20);
        assertEquals(HaprohPopulationSize.logLikelihood(empty,1000)+HaprohPopulationSize.logLikelihood(single,1000),
                HaprohPopulationSize.logLikelihood(m,1000),1e-10);
        var p = HaprohPopulationSize.profile(empty,100,1e5,11,1.92);
        assertEquals(10,p.best());
        assertEquals(10,p.upper());
    }

    private static HaprohSegments.Block block(double start, double end, String chromosome, long length) {
        return new HaprohSegments.Block(0,length,start,end,length,end-start,"I",chromosome,1L,length);
    }
}
