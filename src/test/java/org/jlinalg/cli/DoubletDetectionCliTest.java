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

class DoubletDetectionCliTest {
    @TempDir Path temp;
    static final String HEAD = "cell\tkind\titer1\titer2\n";
    static final String FIXTURE = HEAD + "a\tobserved\t1\t2\nb\tobserved\t2\t1\n"
            + "c\tobserved\t2\t2\nd\tobserved\t2\t2\ns1\tsynthetic\t1\t1\ns2\tsynthetic\t2\t2\n";

    private Path run(int code, String body, String... options) throws Exception {
        Path input = temp.resolve("i.tsv"), out = temp.resolve("results");
        if (body != null) Files.writeString(input, body);
        var args = new ArrayList<>(List.of(options));
        args.addAll(List.of(args.get(0).equals("fit") ? "--counts" : "--partitions",
                input.toString(),"--out",out.toString()));
        var error = new ByteArrayOutputStream();
        assertEquals(code, DoubletDetectionCli.run(args.toArray(String[]::new),System.out,new PrintStream(error)),
                error.toString());
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(error.toString().contains(code == 2 ? "FAIL2" : "SKIP3"));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
            assertFalse(Files.exists(out.resolve("calls.tsv")));
            assertFalse(Files.exists(out.resolve("counts.bin")));
        }
        return out;
    }

    @Test void strictTailAndInclusiveVoter() throws Exception {
        Path out = run(0,FIXTURE,"score","--p","0.1","--voter","0.5");
        String[] a = Files.readAllLines(out.resolve("calls.tsv")).get(1).split("\t");
        assertEquals("1",a[2]);
        assertEquals(0.5,Double.parseDouble(a[3]));
        assertEquals(-(Math.log(1.0/15)+Math.log(.4))/2,Double.parseDouble(a[4]),1e-12);
        assertEquals("1",a[5]);
        assertEquals(List.of("cell","c","d"),Files.readAllLines(out.resolve("retained.tsv")));
    }

    @Test void missingAndInfiniteMasked() throws Exception {
        String s = HEAD + "a\tobserved\t-1\t1\nb\tobserved\t0\t1\nc\tobserved\t0\t1\ns\tsynthetic\t1\t1\n";
        Path d = run(0,s,"score");
        assertEquals("a\t0\t0\tNA\tNA\tNA", Files.readAllLines(d.resolve("calls.tsv")).get(1));
        assertTrue(Files.readAllLines(d.resolve("calls.tsv")).get(2).startsWith("b\t1\t0"));
        assertEquals(List.of("cell","b","c"),Files.readAllLines(d.resolve("retained.tsv")));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("No call for 1"));
        assertTrue(Files.readString(d.resolve("logp.tsv")).contains("NaN\t-Infinity"));
    }

    @Test void missingInput() throws Exception { run(3,null,"score"); }
    @Test void duplicateId() throws Exception { run(2,FIXTURE.replace("b\tobserved","a\tobserved"),"score"); }
    @Test void badCommunity() throws Exception { run(2,FIXTURE.replace("observed\t1","observed\t-2"),"score"); }
    @Test void wrongIterations() throws Exception { run(2,FIXTURE.replace("iter2","iter3"),"score"); }
    @Test void noSyntheticCells() throws Exception { run(2,FIXTURE.replace("synthetic","observed"),"score"); }
    @Test void invalidThreshold() throws Exception { run(2,FIXTURE,"score","--voter","1.1"); }
    @Test void invalidP() throws Exception { run(2,FIXTURE,"score","--p","0"); }
    @Test void oneIteration() throws Exception { run(2,"x","fit","--python","unknown","--iterations","1"); }

    private void malformed(String data, String reason) throws Exception {
        run(2,"cell\tgene\tcount\n"+data,"fit","--python","unknown");
        assertTrue(Files.readString(temp.resolve("results/WARNINGS.md")).contains(reason));
    }
    @Test void duplicateGene() throws Exception { malformed("a\tg\t1\na\tg\t1\n","Duplicate cell"); }
    @Test void repeatedCell() throws Exception { malformed("a\tg\t1\nb\tg\t2\na\th\t3\n","together"); }
    @Test void invalidCount() throws Exception { malformed("a\tg\t0\n","count"); }
    @Test void missingProvider() throws Exception {
        var data = new StringBuilder("cell\tgene\tcount\n");
        for (int i=0;i<35;i++) data.append("c").append(i).append("\tg").append(i).append("\t2\n");
        run(3,data.toString(),"fit","--python",temp.resolve("absent").toString());
    }
}
