/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ImcRtoolsCliTest {
    @TempDir Path dir;
    private Path write(String file,String contents) throws IOException {
        return Files.writeString(dir.resolve(file),contents);
    }
    private int run(String op,String dest,String... opts) {
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(dest).toString()));
        args.addAll(List.of(opts));
        return ImcRtoolsCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    private static final String HEADER="cell_id\timage\tx\ty\tcell_type\n";

    @Test void signedDistancesAreGroupedByImageAndDegenerateImagesHaveMissingDistances() throws Exception {
        Path cells=write("cells.tsv",HEADER+"a\tr1\t0\t0\tDC\nb\tr2\t1\t0\tDC\nc\tr1\t3\t4\tCD8T\n");
        assertEquals(0,run("distances","dist","--cells",cells.toString(),"--target","DC"));
        assertEquals(List.of("cell_id\timage\tcell_type\ttarget\tsigned_distance",
                "a\tr1\tDC\tDC\t-5.0","c\tr1\tCD8T\tDC\t5.0","b\tr2\tDC\tDC\tNA"),
                Files.readAllLines(dir.resolve("dist/distances.tsv")));
        assertTrue(Files.readString(dir.resolve("dist/WARNINGS.md")).contains("1 images"));
    }

    @Test void dyadThresholdAndSourceMissingValueReplacementArePreserved() throws Exception {
        Path cells=write("cells.tsv",HEADER+
            "a\tr1\t0\t0\tDC\nb\tr1\t15\t0\tCD8T\nc\tr1\t0\t2\tCD8T\nd\tr1\t0\t17\tMacrophages\n"+
            "e\tr2\t0\t0\tCD8T\nf\tr2\t30\t0\tMacrophages\n");
        assertEquals(0,run("dyads","dy","--cells",cells.toString()));
        List<String> lines=Files.readAllLines(dir.resolve("dy/dyads.tsv"));
        assertTrue(lines.get(1).contains("\tfalse\ttrue\t"));
        assertTrue(lines.get(2).endsWith("\tfalse\tfalse\t15.0\t(0,15]"));
        assertTrue(lines.get(4).endsWith("\tfalse\tfalse\t15.0\t(0,15]"));
        assertTrue(lines.get(5).endsWith("\ttrue\ttrue\t-30.0\t(-Inf,0]"));
        assertTrue(lines.get(6).endsWith("\tfalse\tfalse\t30.0\t(15,30]"));
    }

    @Test void neighborCountsUseOutgoingRowsAndIsolatesStayZero() throws Exception {
        Path cells=write("cells.tsv",HEADER+"a\tr1\t0\t0\tDC\nb\tr1\t3\t4\tCD8T\nc\tr2\t3\t4\tDC\n");
        Path edges=write("edges.tsv","from\tto\na\tb\na\tb\nb\ta\n");
        assertEquals(0,run("neighbors","count","--cells",cells.toString(),"--edges",edges.toString()));
        assertEquals(List.of("cell_id\timage\tdegree\tphenotype:CD8T\tphenotype:DC","a\tr1\t2\t2\t0","b\tr1\t1\t0\t1","c\tr2\t0\t0\t0"),
                    Files.readAllLines(dir.resolve("count/counts.tsv")));
        assertTrue(Files.readString(dir.resolve("count/proportions.tsv")).contains("a\tr1\t2\t1.0\t0.0"));
        Files.writeString(edges,"from\tto\na\tc\n");
        assertEquals(2,run("neighbors","bad","--cells",cells.toString(),"--edges",edges.toString()));
        assertFalse(Files.exists(dir.resolve("bad/counts.tsv")));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("crosses image"));
        assertEquals(3,run("graph","absent","--cells",cells.toString(),"--rscript",dir.resolve("absent-rscript").toString()));
        assertFalse(Files.exists(dir.resolve("absent/edges.tsv")));
    }

    @Test void queryTreeMatchesBruteForceAcrossLeafBoundaries() {
        var rng=new Random(1944);
        double[][] pts=new double[731][2];
        for (var xy:pts) {xy[0]=rng.nextInt(400);xy[1]=rng.nextInt(400);}
        var tree=new TissueSpatialIndex(pts);
        for (int i=0;i<173;i++) {
            double[] q={rng.nextDouble()*440-20,rng.nextDouble()*440-20};
            double want=Arrays.stream(pts).mapToDouble(xy->Math.hypot(q[0]-xy[0],q[1]-xy[1])).min().orElseThrow();
            assertEquals(want,tree.nearestDistance(q),1e-11);
        }
    }
}
