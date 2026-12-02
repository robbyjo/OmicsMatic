/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SoftImputeCliTest {
    @TempDir Path root;
    private int run(String... args) {
        try (var out=new PrintStream(new ByteArrayOutputStream())) {return SoftImputeCli.run(args,out,out);}
    }
    @Test void nativeShrinkagePreservesObservedValuesAndIds() throws Exception {
        Path input=root.resolve("x.csv"), dest=root.resolve("fit");
        Files.writeString(input,"ID,x,y,z\n001,1,2,\n002,3,,4\nNA,,2,4\n");
        assertEquals(0,run("--input",input.toString(),"--id-column","ID","--lambdas","1000","--profile","svd-java","--out",dest.toString()));
        assertEquals("\"ID\",\"x\",\"y\",\"z\"\n\"001\",1.0,2.0,0.0\n\"002\",3.0,0.0,4.0\n\"NA\",0.0,2.0,4.0\n",
                     Files.readString(dest.resolve("results/completed.csv")));
        assertTrue(Files.readString(dest.resolve("results/fit.csv")).contains("1000.0,0,3,3,3,false"));
    }
    @Test void missingRuntimeSkipsAndBadPenaltiesFailWithoutOutput() throws Exception {
        Path input=root.resolve("x.csv");Files.writeString(input,"ID,x,y\n01,2,\n02,,3\n");
        var skip=root.resolve("skip");var fail=root.resolve("fail");
        assertEquals(3,run("--input",input.toString(),"--id-column","ID","--profile","mdd","--rscript",root.resolve("absent").toString(),"--out",skip.toString()));
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("--allow-install"));
        assertEquals(2,run("--input",input.toString(),"--id-column","ID","--profile","cv","--lambdas","0.5,0.5","--out",fail.toString()));
        assertFalse(Files.exists(skip.resolve("results")));assertFalse(Files.exists(fail.resolve("results")));
    }
}
