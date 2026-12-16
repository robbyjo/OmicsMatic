/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MsmcTrajectoryTest {
    @TempDir Path tmp;
    private static final String BASE = "time_index\tleft_time_boundary\tright_time_boundary\t";

    private Path input(String name, String data) throws Exception {
        Path dst = tmp.resolve(name);
        Files.writeString(dst, BASE + data);
        return dst;
    }

    private int run(String directory, Path input, String... extra) throws Exception {
        var args = new ArrayList<>(List.of("trajectory", "--input", input.toString(), "--mu", "0.001",
                "--generation-years", "25", "--out", tmp.resolve(directory).toString()));
        args.addAll(Arrays.asList(extra));
        try (var sink = new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return MsmcTrajectory.run(args.toArray(String[]::new), sink, sink);
        }
    }

    private String[] values(String dir, int index) throws Exception {
        return Files.readAllLines(tmp.resolve(dir + "/trajectory.tsv")).get(index + 1).split("\t");
    }

    @Test void singleOriginalAndMsmc2UseDiploidScalingAndOpenBoundary() throws Exception {
        for (String name : List.of("lambda_00", "lambda")) {
            var input = input(name + ".txt", name + "\n0\t-0\t0.002\t5\n1\t0.002\tinf\t2\n");
            assertEquals(0, run(name, input));
            assertArrayEquals(new String[]{"0","0.0","2.0","0.0","50.0","5.0","100.0"}, values(name, 0));
            assertArrayEquals(new String[]{"1","2.0","inf","50.0","inf","2.0","250.0"}, values(name, 1));
        }
    }

    @Test void sampleAgeAddsCalendarCoordinatesWithoutChangingTimeSinceSampling() throws Exception {
        var input = input("ancient.txt", "lambda_00\n0 0 .002 5\n1 .002 inf 2\n");
        assertEquals(0, run("dated", input, "--sample-age-years", "2100"));
        assertArrayEquals(new String[]{"0","0.0","2.0","0.0","50.0","5.0","100.0","2100.0","2150.0"}, values("dated",0));
        assertEquals("inf",values("dated",1)[8]);
    }

    @Test void twoPopulationOriginalKeepsUnclippedRatioAndUndefinedRates() throws Exception {
        var input = input("joint.txt", "lambda_00 lambda_01 lambda_11\n0 0 .5 2 4 2\n1 .5 inf 0 1 0\n");
        assertEquals(0, run("joint", input));
        assertEquals("2.0",values("joint",0)[10]);
        assertEquals("NA",values("joint",1)[6]);
        assertEquals("NA",values("joint",1)[9]);
        assertEquals("NA",values("joint",1)[10]);
        assertTrue(Files.readString(tmp.resolve("joint/WARNINGS.md")).contains("Zero within-population"));
        assertEquals(2,run("no-common-age",input,"--sample-age-years","2100"));
    }

    @Test void threeInputsFollowUpperExclusiveBoundariesAndOriginalTerminalRule() throws Exception {
        var cross = input("cross.txt","lambda\n0 0 1 4\n1 1 inf 8\n");
        var a = input("within-a.txt","lambda\n0 0 .3 2\n1 .3 2 4\n2 2 inf 6\n");
        var b = input("within-b.txt","lambda\n0 0 .5 8\n1 .5 inf 12\n");
        assertEquals(0,run("combined",cross,"--within0",a.toString(),"--within1",b.toString()));
        String[] first = values("combined",0), last = values("combined",1);
        assertEquals(3.4,Double.parseDouble(first[5]),1e-14);
        assertEquals(10,Double.parseDouble(first[8]),1e-14);
        assertEquals(8.0/13.4,Double.parseDouble(first[10]),1e-14);
        assertEquals(16.0/18.0,Double.parseDouble(last[10]),1e-14);
        var combined = tmp.resolve("combined/combined.final.txt");
        assertEquals(0,run("roundtrip",combined));
        assertArrayEquals(Files.readAllBytes(tmp.resolve("combined/trajectory.tsv")),Files.readAllBytes(tmp.resolve("roundtrip/trajectory.tsv")));
    }

    @Test void invalidEstimatesAndInsufficientCoverageDoNotPublishPartialCurves() throws Exception {
        var missing = tmp.resolve("absent.txt");
        assertEquals(3,run("missing",missing));
        var rates = input("good.txt","lambda\n0 0 1 1\n1 1 inf 2\n");
        var shortGrid = input("short.txt","lambda\n0 0 .2 2\n");
        assertEquals(2,run("gap",rates,"--within0",rates.toString(),"--within1",shortGrid.toString()));
        assertEquals(2,run("one-within",rates,"--within0",rates.toString()));
        var invalid = List.of("0 0 1 -1","0 0 inf NaN","0 0 1 1\n1 .9 inf 1","0 0 1 1\n2 1 inf 2","0 0 0 2");
        for (int i=0;i<invalid.size();i++) {
            var bad = input("bad"+i+".txt","lambda\n"+invalid.get(i)+"\n");
            assertEquals(2,run("bad"+i,bad));
            assertFalse(Files.exists(tmp.resolve("bad"+i+"/trajectory.tsv")));
        }
        for (String dir : List.of("gap","one-within","missing")) {
            assertTrue(Files.isRegularFile(tmp.resolve(dir+"/WARNINGS.md")));
            assertFalse(Files.exists(tmp.resolve(dir+"/combined.final.txt")));
            assertFalse(Files.exists(tmp.resolve(dir+"/trajectory.tsv")));
        }
    }
}
