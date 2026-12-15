/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MatlabBootciTest {
    @TempDir Path dir;
    private int run(String dest, String... opts) {
        var args = new ArrayList<>(List.of("matlab","bootci","--out",dir.resolve(dest).toString()));
        args.addAll(List.of(opts));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),sink,sink);
        }
    }
    @Test void replaysPairedColumnsAndRespectsGroupBoundaries() throws IOException {
        var input = Files.writeString(dir.resolve("paired.tsv"),"g\tx\ty\nA\t0\t10\nB\t7\t8\nA\t2\t14\n");
        var indices = Files.writeString(dir.resolve("indices.tsv"),"group\treplicate\tindices\n"
            +"A\t1\t1,1\nA\t2\t1,2\nA\t3\t2,1\nA\t4\t2,2\nB\t1\t1\nB\t2\t1\nB\t3\t1\nB\t4\t1\n");
        assertEquals(0,run("ok","--input",input.toString(),"--values","x,y","--group","g",
                           "--indices",indices.toString(),"--nboot","4","--alpha","0.5"));
        var table = Files.readAllLines(dir.resolve("ok/intervals.tsv"));
        var row = table.get(1).split("\t");
        assertEquals(0.5, Double.parseDouble(row[7]), 1e-12);
        assertEquals(1.5, Double.parseDouble(row[8]), 1e-12);
        assertEquals("NA", table.get(3).split("\t")[7]);
        assertTrue(Files.readString(dir.resolve("ok/WARNINGS.md")).contains("group B"));
        var reps=Files.readAllLines(dir.resolve("ok/bootstat.tsv"));
        assertEquals(17,reps.size());
        assertEquals("A\t4\ty\t14.0",reps.get(8));
    }
    @Test void initializesMt19937AndEmitsDeterministicReplicates() throws IOException {
        var p=Files.writeString(dir.resolve("simple.tsv"),"x\n1\n2\n3\n");
        for(String dest:List.of("first","second"))
            assertEquals(0,run(dest,"--input",p.toString(),"--values","x","--type","per","--seed","1","--nboot","3"));
        var actual=Files.readAllLines(dir.resolve("first/bootstat.tsv"));
        assertEquals(actual,Files.readAllLines(dir.resolve("second/bootstat.tsv")));
        // NumPy RandomState(1).random_sample(9), scaled to three row indices.
        assertEquals(2.0,Double.parseDouble(actual.get(1).split("\t")[3]));
        assertEquals(1.0,Double.parseDouble(actual.get(2).split("\t")[3]));
        assertEquals(5.0/3,Double.parseDouble(actual.get(3).split("\t")[3]));
    }
    @Test void distinguishesIntervalTypesAndRespectsTies() {
        double[] x={0,0,6}, draws={0,0,2,2,4,4};
        var adjusted=MatlabBootstrapIntervals.interval(x,2,draws,0.4,"bca");
        assertEquals(0,adjusted.bias(),1e-12);
        assertEquals(48/(6*Math.pow(24,1.5)),adjusted.acceleration(),1e-12);
        var cper=MatlabBootstrapIntervals.interval(x,2,draws,0.4,"cper");
        var per=MatlabBootstrapIntervals.interval(x,2,draws,0.4,"per");
        assertEquals(per.lower(),cper.lower(),1e-12);
        assertEquals(per.upper(),cper.upper(),1e-12);
        var norm=MatlabBootstrapIntervals.interval(x,2,draws,0.05,"norm");
        assertEquals(2-1.959963984540054*Math.sqrt(3.2),norm.lower(),1e-10);
        assertEquals(0,MatlabBootstrapIntervals.percentile(draws,0));
        assertEquals(4,MatlabBootstrapIntervals.percentile(draws,1));
        assertEquals(1,MatlabBootstrapIntervals.percentile(draws,1.0/3));
    }
    @Test void skipsMissingFilesAndDiscardsPartiallyWrittenOutputs() throws IOException {
        assertEquals(3,run("missing","--input",dir.resolve("absent").toString(),"--values","x"));
        var input=Files.writeString(dir.resolve("x.tsv"),"x\n4\n5\n");
        var bad=Files.writeString(dir.resolve("bad.tsv"),"group\treplicate\tindices\nall\t1\t1,1\nall\t2\t3,1\n");
        assertEquals(2,run("bad","--input",input.toString(),"--values","x","--nboot","2","--indices",bad.toString()));
        assertFalse(Files.exists(dir.resolve("bad/bootstat.tsv")));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("outside 1..2"));
    }
}
