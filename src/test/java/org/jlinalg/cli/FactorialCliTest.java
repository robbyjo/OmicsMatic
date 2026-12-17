/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FactorialCliTest {
    @TempDir Path tmp;
    private static final String ORD="id\tA\tB\tvalue\n1\ta\tx\t2\n2\ta\tx\t4\n3\ta\ty\t6\n4\ta\ty\t8\n"
            +"5\tb\tx\t2\n6\tb\tx\t3\n7\tb\ty\t9\n8\tb\ty\t5\n";
    private String file(String s) throws Exception {
        return Files.writeString(Files.createTempFile(tmp,"f",".tsv"),s).toString();
    }
    private Path run(int code,String mode,String data,String... args) throws Exception {
        var d=tmp.resolve(UUID.randomUUID().toString());
        var opts=new ArrayList<>(List.of(mode,"--input",data==null ? tmp.resolve("absent.tsv").toString() : file(data),
                "--out",d.toString()));
        opts.addAll(List.of(args));
        var log=new ByteArrayOutputStream();
        var stream=new PrintStream(log);
        assertEquals(code,FactorialCli.run(opts.toArray(String[]::new),stream,stream),log.toString());
        if (code!=0) {
            assertTrue(log.toString().contains(code==2?"FAIL2":"SKIP3"));
            try (var paths=Files.list(d)) {
                assertFalse(paths.anyMatch(p->p.toString().endsWith(".tsv")));
            }
        }
        return d;
    }
    @Test void writesMultipleFamilies() throws Exception {
        var d=run(0,"ordinary",ORD,"--compare","B-within-A","--adjust","sidak");
        assertEquals(3,Files.readAllLines(d.resolve("pairs.tsv")).size());
        assertEquals(4,Files.readAllLines(d.resolve("anova.tsv")).size());
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("separately"));
    }
    @Test void enforcesIndependenceAndValidOptions() throws Exception {
        run(2,"ordinary",ORD.replace("8\tb","7\tb"));
        run(2,"ordinary",ORD,"--adjust","none");
        run(2,"ordinary",ORD,"--compare","cells","--adjust","unknown");
        run(2,"ordinary",ORD.replace("x\t4","x\tNA"));
        run(3,"ordinary",null);
    }
    @Test void repeatedRequiresCompleteBlocks() throws Exception {
        String data="subject\tA\tB\tvalue\n1\ta\tx\t2\n1\ta\ty\t1\n2\ta\tx\t6\n2\ta\ty\t7\n"
                +"3\tb\tx\t4\n3\tb\ty\t8\n4\tb\tx\t9\n4\tb\ty\t5\n";
        var d=run(0,"repeated",data);
        assertEquals(4,Files.readAllLines(d.resolve("anova.tsv")).size());
        run(2,"repeated",data.replace("4\tb\ty\t5\n",""));
        run(2,"repeated",data,"--correction","other");
    }
    @Test void computesCorrelatedDifferencesAndChecksLevelOrder() throws Exception {
        String data="level\testimate\nX\t2\nY\t3\n";
        String cov=file("level\tX\tY\nX\t1\t0.5\nY\t0.5\t1\n");
        var out=run(0,"contrasts",data,"--df","15","--covariance",cov);
        var row=Files.readAllLines(out.resolve("pairs.tsv")).get(1).split("\t");
        assertEquals(-1,Double.parseDouble(row[3]));
        assertEquals(1,Double.parseDouble(row[4]));
        run(2,"contrasts",data.replace("X","Z"),"--df","15","--covariance",cov);
        run(3,"contrasts",data,"--df","15","--covariance",tmp.resolve("absent.tsv").toString());
    }
    @Test void letterThresholdIsStrict() throws Exception {
        String p="level\tX\tY\tZ\nX\t1\t0.05\t0.04\nY\t0.05\t1\t0.6\nZ\t0.04\t0.6\t1\n";
        var out=run(0,"letters",p);
        assertEquals(List.of("level\tletters","X\ta","Y\tab","Z\tb"),Files.readAllLines(out.resolve("letters.tsv")));
        run(2,"letters",p.replace("X\t1","X\t0"));
        run(2,"letters",p.replace("X\t1","Y\t1"));
        run(2,"letters",p,"--alpha","1");
    }
}
