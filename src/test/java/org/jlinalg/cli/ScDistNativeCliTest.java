/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScDistNativeCliTest {
    @TempDir Path dir;

    @Test void releaseSquaredDistanceAndItsVarianceUseOriginalPowers() {
        var pcs=List.of(new ScDistNativeModel.Pc(1,3,2,9),new ScDistNativeModel.Pc(2,1,.5,20));
        var obs=ScDistNativeModel.observed(pcs,false);
        assertEquals(5.75,obs.squared());
        assertEquals(Math.sqrt(89.25),obs.se(),1e-13);
        assertEquals(6.25,obs.w());
        assertEquals(4,obs.wMax());
        var onlyNoise=List.of(new ScDistNativeModel.Pc(1,0,2,9));
        assertEquals(-4,ScDistNativeModel.observed(onlyNoise,false).squared());
        var truncated=ScDistNativeModel.observed(onlyNoise,true);
        assertEquals(0,truncated.squared());
        assertEquals(0,truncated.se());
        assertTrue(truncated.varianceClipped());
    }

    @Test void typeSevenIntervalsAndStrictAddOneTails() {
        assertEquals(.075,ScDistNativeModel.quantile(new double[]{0,1,2,3},.025),1e-15);
        assertEquals(1.5,ScDistNativeModel.quantile(new double[]{0,1,2,3},.5));
        assertEquals(.4,ScDistNativeModel.tail(new double[]{1,2,2,3},2),1e-14);
        assertEquals(.2,ScDistNativeModel.tail(new double[]{1,2,2,3},4),1e-14);
    }

    private int run(Path c, Path l, Path output) {
        var args=new ArrayList<>(List.of("--components",c.toString(),"--seed","123","--out",output.toString()));
        if (l!=null) args.addAll(List.of("--loadings",l.toString()));
        try (var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return ScDistNativeCli.run(args.toArray(String[]::new),quiet,quiet);
        }
    }

    @Test void fullCommandProducesPosteriorAndKeyedGeneProjection() throws IOException {
        var c=Files.writeString(dir.resolve("c.tsv"),"cluster\tpc\tbeta\tse\tdf\nA\tPC2\t-2\t0.25\t25\nA\tPC1\t3\t0.2\t47\n");
        var l=Files.writeString(dir.resolve("l.tsv"),"gene\tcluster\tloading\tpc\ng1\tA\t0.8\t2\ng2\tA\t-0.8\t1\ng1\tA\t0.6\t1\ng2\tA\t0.6\t2\n");
        var output=dir.resolve("out");
        assertEquals(0,run(c,l,output));
        var genes=Files.readAllLines(output.resolve("genes.tsv"));
        assertEquals(3,genes.size());
        assertEquals(.2,Double.parseDouble(genes.get(1).split("\t")[2]),1e-14);
        assertEquals(-3.6,Double.parseDouble(genes.get(2).split("\t")[2]),1e-14);
        var v=Files.readAllLines(output.resolve("results.tsv")).get(1).split("\t");
        assertTrue(Double.parseDouble(v[1])>3 && Double.parseDouble(v[1])<4);
        assertTrue(Double.parseDouble(v[2])<Double.parseDouble(v[1]) && Double.parseDouble(v[1])<Double.parseDouble(v[3]));
        assertEquals(1.0/100001,Double.parseDouble(v[4]));
        var again=dir.resolve("again");
        assertEquals(0,run(c,null,again));
        assertEquals(-1,Files.mismatch(output.resolve("results.tsv"),again.resolve("results.tsv")));
    }

    @Test void incompleteOrUnestimableInputsFail() throws IOException {
        var file=dir.resolve("c.tsv");
        String head="cluster\tpc\tbeta\tse\tdf\n";
        var invalid=List.of("A\t1\t1\t0\t4\n","A\t1\tNaN\t1\t4\n","A\t1\t0\t1\t0\n","A\t2\t0\t1\t9\n","A\t1\t0\t1\t9\nA\t1\t2\t1\t8\n");
        for (int i=0;i<invalid.size();i++) {
            Files.writeString(file,head+invalid.get(i));
            assertEquals(2,run(file,null,dir.resolve("bad"+i)));
        }
        Files.writeString(file,head+"A\t1\t3\t0.2\t8\nA\t2\t2\t0.35\t15\n");
        var incomplete=Files.writeString(dir.resolve("bad-load.tsv"),"cluster\tgene\tpc\tloading\nA\tg\t1\t0.5\n");
        assertEquals(2,run(file,incomplete,dir.resolve("bad-load")));
        assertFalse(Files.exists(dir.resolve("bad-load/results.tsv")));
    }
}
