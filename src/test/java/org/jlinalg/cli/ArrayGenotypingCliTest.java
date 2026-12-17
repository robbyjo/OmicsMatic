/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ArrayGenotypingCliTest {
    @TempDir Path dir;
    static final String INPUT = "sample_id\tprobeset_id\ta\tb\n";
    static final String MODELS = "#%SnpPosteriorFormatVer=1\nid\tBB\tAB\tAA\n";
    static final String CLUSTERS = "-2,0.1,2,2,10,0.1,0\t0,0.1,2,2,10,0.1,0\t2,0.1,2,2,10,0.1,0\n";

    private Path file(String name, String contents) throws Exception {
        return Files.writeString(dir.resolve(name),contents);
    }

    private Path check(int code, String op, String name, String rows, String... more) throws Exception {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of(op,"--input",file(name+".tsv",rows).toString(),"--out",out.toString()));
        args.addAll(List.of(more));
        var buffer = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buffer)) {
            int result = ArrayGenotypingCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,result,buffer::toString);
        }
        if (code!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3 ? "SKIP3":"FAIL2"));
            assertFalse(Files.exists(out.resolve("calls.tsv")));
            assertFalse(Files.exists(out.resolve("samples.tsv")));
        }
        return out;
    }

    @Test void mvaCentersBackgroundAndRates() throws Exception {
        String model = file("post",MODELS+"p\t"+CLUSTERS).toString();
        Path out = check(0,"call","centers",INPUT+"s1\tp\t2048\t512\ns2\tp\t1024\t1024\n"
                +"s3\tp\t512\t2048\ns4\tp\t0\t0\ns5\tp\tNA\tNA\n","--models",model);
        var calls = Files.readAllLines(out.resolve("calls.tsv"));
        assertTrue(calls.get(1).contains("\t2.0\t10.0\t"));
        assertTrue(calls.get(1).endsWith("\tAA\tAA"));
        assertTrue(calls.get(2).endsWith("\tAB\tAB"));
        assertTrue(calls.get(3).endsWith("\tBB\tBB"));
        assertTrue(calls.get(4).endsWith("\tNC"));
        assertTrue(calls.get(5).endsWith("\tNA\tNC"));
        assertTrue(Files.readString(out.resolve("probesets.tsv")).contains("p\t1\t1\t1\t2\t0.6\t0.5"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("0.001"));
    }

    @Test void ninetyFivePercentIsInclusive() throws Exception {
        var post = new StringBuilder(MODELS);
        var data = new StringBuilder(INPUT);
        for (int k=0;k<20;k++) post.append("p").append(k).append("\t").append(CLUSTERS);
        for (int s=1;s<=2;s++) for (int k=0;k<20;k++)
            data.append("s").append(s).append("\tp").append(k).append(k<s ? "\tNA\tNA\n" : "\t1024\t1024\n");
        var out = check(0,"call","qc",data.toString(),"--models",file("post",post.toString()).toString());
        var rows = Files.readAllLines(out.resolve("samples.tsv"));
        assertTrue(rows.get(1).endsWith("\t0.95\t1.0\ttrue"));
        assertTrue(rows.get(2).endsWith("\t0.9\t1.0\tfalse"));
    }

    @Test void tiedPosteriorUsesBbAndRequiresConfidence() throws Exception {
        var same = "0,1,1,2,10,1,0";
        String post = file("post",MODELS+"p\t"+String.join("\t",same,same,same)+"\n").toString();
        Path out = check(0,"call","tie",INPUT+"s1\tp\t1024\t1024\n","--models",post,"--ocean","0");
        assertTrue(Files.readAllLines(out.resolve("calls.tsv")).get(1).endsWith("\tBB\tNC"));
    }

    @Test void contrastQcRetainsThresholdEquality() throws Exception {
        var out = check(0,"dqc","dish","sample_id\tchannel\tcontrast\n"
                +"S\tGC\t-1\nS\tGC\t0\nS\tGC\t1\nS\tAT\t2\nS\tAT\t1\n","--minimum","0.5");
        assertTrue(Files.readString(out.resolve("dish.tsv")).contains("S\t2\t3\t0.0\t1.0\t2.0\t1\t0.5\ttrue"));
    }

    @Test void missingAndInvalidModelsOrPairsAreNotPublished() throws Exception {
        String model = file("post",MODELS+"p\t"+CLUSTERS).toString();
        String row = "s\tp\t1\t1\n";
        check(3,"call","unknown",INPUT+"s\tq\t1\t2\n","--models",model);
        check(2,"call","dup",INPUT+row+row,"--models",model);
        check(2,"call","block",INPUT+row+"t\tp\t1\t2\n"+row,"--models",model);
        check(2,"call","oneNA",INPUT+"s\tp\t1\tNA\n","--models",model);
        String invalid = file("invalid",MODELS+"p\t"+CLUSTERS.replace("0.1,0","0.1,1")).toString();
        check(2,"call","cov",INPUT+row,"--models",invalid);
        String two = file("post2",MODELS+"p\t"+CLUSTERS+"q\t"+CLUSTERS).toString();
        check(2,"call","gap",INPUT+row,"--models",two);
    }
}
