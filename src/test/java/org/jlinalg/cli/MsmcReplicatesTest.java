/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MsmcReplicatesTest {
    @TempDir Path tmp;
    private static final String LONG = "group\treplicate\ttime_years\tvalue\n";
    private static final String RCCR = "relative_cross_coalescence";

    private Path file(String name, String data) throws Exception {
        return Files.writeString(tmp.resolve(name), data);
    }

    private int run(String dest, Path input, String metric, String... options) throws Exception {
        var args = new ArrayList<>(List.of("replicates", "--input", input.toString(), "--metric", metric,
                "--out", tmp.resolve(dest).toString()));
        args.addAll(Arrays.asList(options));
        try (var quiet = new PrintStream(OutputStream.nullOutputStream())) {
            return MsmcOriginal.run(args.toArray(String[]::new), quiet, quiet);
        }
    }

    private String[] row(String file, int i) throws Exception {
        return Files.readAllLines(tmp.resolve(file)).get(i).split("\t", -1);
    }

    @Test void usesIndependentNamedGroupsAndSampleSemEvenAtLargeBaseline() throws Exception {
        Path input = file("points.tsv", LONG + "A\tr1\t10\t10000000000000000\nA\tr2\t10\t10000000000000002\n"
                + "B\tr1\t10\t42\n");
        assertEquals(0, run("ok", input, "ne_0"));
        assertEquals("1.0", row("ok/summary.tsv",1)[5]);
        assertArrayEquals(new String[]{"B","10.0","1","1","42.0","NA"}, row("ok/summary.tsv",2));
        assertFalse(Files.exists(tmp.resolve("ok/crossings.tsv")));
        assertTrue(Files.readString(tmp.resolve("ok/WARNINGS.md")).contains("fewer than two"));
    }

    @Test void checksCoordinatesAndInterpolatesOnlyWithinAdjacentFiniteMeasurements() throws Exception {
        Path p = file("p", LONG + "A\tx\t10\t1\nA\tx\t20\t5\nA\tx\t30\tNA\n" +
                "A\ty\t12\t2\nA\ty\t18\t8\nA\ty\t25\t6\n");
        assertEquals(2, run("badgrid", p, "ne_0"));
        assertFalse(Files.exists(tmp.resolve("badgrid/summary.tsv")));
        Path x = file("grid","time_years\n5\n15\n23\n30\n");
        assertEquals(0, run("aligned", p, "ne_0", "--times", x.toString()));
        assertArrayEquals(new String[]{"A","5.0","2","0","NA","NA"}, row("aligned/summary.tsv",1));
        assertArrayEquals(new String[]{"A","15.0","2","2","4.0","1.0"}, row("aligned/summary.tsv",2));
        assertEquals("1", row("aligned/summary.tsv",3)[3]);
        assertEquals("NA", row("aligned/summary.tsv",4)[4]);
    }

    @Test void summarizesMeanOfActualFiniteIntervalMidpointsFromNormalTrajectories() throws Exception {
        var lines = new String[]{"0 0 2 5\n1 2 4 10\n2 4 inf 8\n", "0 0 4 10\n1 4 6 20\n2 6 inf 9\n"};
        for (int i=0; i<lines.length; i++) {
            Path fits = file("fit" + i, "time_index left_time_boundary right_time_boundary lambda\n" + lines[i]);
            try (var q = new PrintStream(OutputStream.nullOutputStream())) {
                assertEquals(0, MsmcOriginal.run(new String[]{"trajectory","--input",fits.toString(),"--mu","1",
                        "--generation-years","1","--out",tmp.resolve("curve" + i).toString()}, q, q));
            }
        }
        Path manifest = file("manifest","group\treplicate\ttrajectory\nA\tx\tcurve0/trajectory.tsv\nA\ty\tcurve1/trajectory.tsv\n");
        assertEquals(2, run("strict",manifest,"ne_0","--coordinate","midpoint"));
        assertEquals(0, run("ordinal",manifest,"ne_0","--coordinate","midpoint","--alignment","index"));
        assertEquals(3, Files.readAllLines(tmp.resolve("ordinal/summary.tsv")).size());
        assertEquals(1.5, Double.parseDouble(row("ordinal/summary.tsv",1)[1]));
        assertEquals(.075, Double.parseDouble(row("ordinal/summary.tsv",1)[4]), 1e-16);
        assertEquals(.025, Double.parseDouble(row("ordinal/summary.tsv",1)[5]), 1e-16);
        assertEquals(4.0, Double.parseDouble(row("ordinal/summary.tsv",2)[1]));
        assertTrue(Files.readString(tmp.resolve("ordinal/WARNINGS.md")).contains("open terminal"));
    }

    private String curve(String group, double... values) {
        var b = new StringBuilder();
        for (int i=0; i<values.length; i++) {
            b.append(group).append("\tx\t").append(10+i*10).append('\t')
                    .append(Double.isNaN(values[i]) ? "NA" : Double.toString(values[i])).append('\n');
        }
        return b.toString();
    }

    @Test void distinguishesExactPlateauMultipleAndCensoredPerReplicate() throws Exception {
        Path p = file("p", LONG + curve("exact",.1,.5,.7) + curve("plateau",.1,.5,.5) +
                curve("multiple",.2,.8,.4) + curve("above",1,1.1,1.2) + curve("below",.2,.2,.2) +
                curve("gap",.2,Double.NaN,.8) + curve("cross",.2,.4,.8));
        assertEquals(0, run("brackets",p,RCCR));
        String f = "brackets/crossings.tsv";
        assertArrayEquals(new String[]{"exact","x","0.5","exact","1","20.0","20.0","20.0"},row(f,1));
        assertArrayEquals(new String[]{"plateau","x","0.5","plateau","1","20.0","30.0","NA"},row(f,3));
        assertArrayEquals(new String[]{"multiple","x","0.5","multiple","2","NA","NA","NA"},row(f,5));
        assertArrayEquals(new String[]{"above","x","0.5","left_censored","0","NA","10.0","NA"},row(f,7));
        assertArrayEquals(new String[]{"below","x","0.5","right_censored","0","30.0","NA","NA"},row(f,9));
        assertEquals("incomplete",row(f,11)[3]);
        assertEquals("bracketed",row(f,13)[3]);
        Path times = file("grid","time_years\n0\n19\n21\n40\n");
        assertEquals(0,run("linear",p,RCCR,"--crossing","linear","--times",times.toString()));
        assertEquals("interpolated",row("linear/crossings.tsv",13)[3]);
        assertEquals(22.5,Double.parseDouble(row("linear/crossings.tsv",13)[7]),1e-12);
    }

    @Test void missingListedFilesAndInvalidRowsPublishOnlyActionableStatus() throws Exception {
        var absent = file("absent","group\treplicate\ttrajectory\nA\tr\tmissing.tsv\n");
        assertEquals(3,run("skip",absent,"ne_0"));
        var bad = file("bad",LONG+"A\tr\t10\t2\nA\tr\t10\t3\n");
        assertEquals(2,run("duplicate",bad,"ne_0"));
        var lengths=file("lengths",LONG+curve("A",.4,.7)+"A\ty\t10\t.3\n");
        assertEquals(2,run("short",lengths,RCCR,"--alignment","index"));
        for (String dest : List.of("skip","duplicate","short")) {
            assertFalse(Files.exists(tmp.resolve(dest+"/summary.tsv")));
            assertFalse(Files.exists(tmp.resolve(dest+"/crossings.tsv")));
            assertTrue(Files.exists(tmp.resolve(dest+"/WARNINGS.md")));
        }
    }
}
