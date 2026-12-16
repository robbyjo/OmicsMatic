/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyGwasModelsTest {
    @TempDir Path tmp;
    private Path input, ld, dest;

    @BeforeEach void setUp() throws IOException {
        input=Files.writeString(tmp.resolve("summary.tsv"),"variant\tbeta\tbeta_se\tn_eff\na\t0.1\t0.1\t100\nb\t-0.2\t0.1\t100\n");
        ld=Files.writeString(tmp.resolve("ld.tsv"),"variant1\tvariant2\tr\nb\tb\t1\na\ta\t1\n");
    }

    private void run(int expected,String op,String... more) throws IOException {
        dest=tmp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of(op,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(List.of(more));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(expected,StudyStatsCli.run(args.toArray(String[]::new),log,log),bytes.toString());
        }
        assertEquals(expected==0,Files.isRegularFile(dest.resolve("results.tsv")));
        if (expected!=0) assertTrue(bytes.toString().contains(expected==3?"SKIP3":"FAIL2"));
    }

    @Test void orthogonalShrinkage() throws IOException {
        run(0,"lassosum2","--ld",ld.toString(),"--nlambda","1","--lambda-min-ratio","0.5","--delta","0.25");
        var result=Files.readAllLines(dest.resolve("results.tsv"));
        assertEquals(-0.08,Double.parseDouble(result.get(2).split("\t")[2]),1e-14);
        assertEquals(3,result.size());
    }

    @Test void triangleAndAlignment() throws IOException {
        Files.writeString(ld,"a\tb\t-0.3\n",StandardOpenOption.APPEND);
        run(0,"lassosum2","--ld",ld.toString());
        assertEquals(121,Files.readAllLines(dest.resolve("grid.tsv")).size());
        Files.writeString(ld,"b\ta\t-0.3\n",StandardOpenOption.APPEND);
        run(2,"lassosum2","--ld",ld.toString());
        Files.writeString(ld,"variant1\tvariant2\tr\na\ta\t1\nx\tx\t1\n");
        run(2,"lassosum2","--ld",ld.toString());
    }

    @Test void noWeightOnFailure() throws IOException {
        run(2,"lassosum2","--ld",ld.toString(),"--maxiter","1");
        run(2,"lassosum2","--ld",ld.toString(),"--delta","0");
        run(3,"lassosum2","--ld",tmp.resolve("missing").toString());
    }

    private static final String HEADER="id\tfamily\tn\tmaf\teffect\talpha\ttrue_model\ttest_model\tsd_y\tcase_rate\n";
    @Test void nullPower() throws IOException {
        Files.writeString(input,HEADER+"x\tlinear\t200\t0.2\t0\t0.05\tadditive\tdominant\t1\tNA\n"
                +"y\tlogistic\t800\t0.1\t1\t0.01\trecessive\t2df\tNA\t0.3\n");
        run(0,"genpwr");
        var res=Files.readAllLines(dest.resolve("results.tsv"));
        assertTrue(res.get(1).endsWith("\t0.05"));
        assertTrue(res.get(2).endsWith("\t0.01"));
    }

    @Test void additiveVariance() throws IOException {
        Files.writeString(input,HEADER+"x\tlinear\t200\t0.25\t0.1\t0.05\tadditive\tadditive\t1\tNA\n");
        run(0,"genpwr");
        String[] res=Files.readAllLines(dest.resolve("results.tsv")).get(1).split("\t");
        assertEquals(-200*Math.log1p(-0.00375),Double.parseDouble(res[5]),1e-13);
        assertTrue(Double.parseDouble(res[7])>0.05);
    }

    @Test void verifyScales() throws IOException {
        Files.writeString(input,HEADER+"x\tlogistic\t200\t0.1\t-0.1\t0.05\tadditive\t2df\tNA\t0.2\n");
        run(2,"genpwr");
        Files.writeString(input,HEADER+"x\tlinear\t200\t0.2\t5\t0.05\tadditive\tdominant\t1\tNA\n");
        run(2,"genpwr");
    }

    @Test void bootstrapUnavailableAndInvalid() throws IOException {
        StringBuilder t=new StringBuilder("variant\tbeta\tse\n");
        for (int i=1;i<=8;i++) t.append("v").append(i).append("\t").append(i).append("\t1\n");
        Files.writeString(input,t);
        run(3,"winnerscurse","--rscript",tmp.resolve("absent").toString());
        run(3,"winnerscurse");
        Files.writeString(input,"v3\t0.4\t0.02\n",StandardOpenOption.APPEND);
        run(2,"winnerscurse");
    }
}
