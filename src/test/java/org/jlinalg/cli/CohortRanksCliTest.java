/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class CohortRanksCliTest {
    @TempDir Path dir;
    static final String HEADER = "id\tgroup\tx\n";
    static final String TIED = HEADER + "a\tA\t1\nb\tA\t1.0\nc\tB\t1\nd\tB\t2\ne\tB\t3\n";
    static final String UNIQUE = HEADER + "a\tA\t1\nb\tA\t2\nc\tB\t3\nd\tB\t4\n";
    private Path run(int expected, String text, String... options) throws IOException {
        Path input=dir.resolve("data.tsv"), out=dir.resolve("result");
        if (text!=null) Files.writeString(input,text);
        var args=new ArrayList<>(List.of("compare","--input",input.toString(),"--out",out.toString(),"--first","A","--second","B"));
        args.addAll(List.of(options));
        var buf=new ByteArrayOutputStream();
        try (var s=new PrintStream(buf)) {
            assertEquals(expected,CohortRanksCli.run(args.toArray(String[]::new),s,s),buf::toString);
        }
        if (expected!=0) {
            assertTrue(buf.toString().contains(expected==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("tests.tsv")));
            assertFalse(Files.exists(out.resolve("summaries.tsv")));
        }
        return out;
    }
    static Map<String,String> test(Path out) throws IOException {
        List<String> lines=Files.readAllLines(out.resolve("tests.tsv"));
        String[] header=lines.get(0).split("\t"), row=lines.get(1).split("\t");
        assertEquals(header.length,row.length);
        var map=new HashMap<String,String>();
        for (int j=0;j<row.length;j++) map.put(header[j],row[j]);
        return map;
    }

    @Test void tiedLabels() throws IOException {
        var r=test(run(0,TIED));
        assertEquals("exact",r.get("method"));
        assertEquals("10",r.get("assignments"));
        assertEquals("3",r.get("tied_observations"));
        assertEquals("4.0",r.get("rank_sum_first"));
        assertEquals("1.0",r.get("u_first"));
        assertEquals("0.6",r.get("p"));
    }
    @Test void oneSided() throws IOException {
        assertEquals("0.3",test(run(0,TIED,"--alternative","less")).get("p"));
    }
    @Test void inclusive() throws IOException {
        assertEquals("1.0",test(run(0,TIED,"--alternative","greater")).get("p"));
    }
    @Test void distinct() throws IOException {
        var out=run(0,UNIQUE);
        assertEquals(1.0/3,Double.parseDouble(test(out).get("p")));
        assertEquals("x\tA\t2\t0\t1\t1.25\t1.5\t1.75\t2",Files.readAllLines(out.resolve("summaries.tsv")).get(1));
    }
    @Test void preserveDecimalDifferences() throws IOException {
        var r=test(run(0,HEADER+"1\tA\t10000000000000000001\n2\tB\t10000000000000000000\n"));
        assertEquals("1.0",r.get("superiority"));
    }
    @Test void omitEachVariable() throws IOException {
        var out=run(0,"id\tgroup\tx\ty\na\tA\t1\t.\nb\tB\t.\t2\nc\tA\tNA\t3\nd\tB\t4\t\n");
        var r=test(out);
        assertEquals("1",r.get("n_first"));
        assertEquals("1",r.get("n_second"));
        assertEquals(3,Files.readAllLines(out.resolve("tests.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("4 missing"));
    }
    @Test void constant() throws IOException {
        var r=test(run(0,HEADER+"a\tA\t-0\nb\tB\t0.00\n"));
        assertEquals("all_tied",r.get("status"));
        assertEquals("NA",r.get("p"));
        assertEquals("0.5",r.get("u_first"));
    }
    @Test void emptyGroup() throws IOException {
        var r=test(run(0,HEADER+"a\tA\t.\nb\tB\t3\n"));
        assertEquals("empty_group",r.get("status"));
        assertEquals("NA",r.get("p"));
    }
    @Test void nearMeanCorrection() throws IOException {
        var r=test(run(0,HEADER+"a\tA\t1\nb\tB\t0\nc\tB\t2\n","--method","asymptotic"));
        assertEquals("1.0",r.get("p"));
        assertEquals("0.0",r.get("z"));
    }
    @Test void exactBoundary() throws IOException {
        StringBuilder s=new StringBuilder(HEADER);
        for(int i=0;i<60;i++) s.append(i).append(i<30?"\tA\t":"\tB\t").append(i).append('\n');
        var r=test(run(0,s.toString()));
        assertEquals("118264581564861424",r.get("assignments"));
        assertEquals(2.0/118264581564861424L,Double.parseDouble(r.get("p")));
    }
    @Test void underflow() throws IOException {
        StringBuilder s=new StringBuilder(HEADER);
        for(int i=0;i<3000;i++) s.append(i).append(i<1500?"\tA\t":"\tB\t").append(i).append('\n');
        var r=test(run(0,s.toString()));
        assertEquals("underflow",r.get("status"));
        assertTrue(Double.parseDouble(r.get("neg_log10_p"))>324);
    }
    @Test void strict() throws IOException { run(2,TIED+"z\tA\t.\n","--missing","error"); }
    @Test void unavailable() throws IOException { run(3,null); }
    @Test void absentGroup() throws IOException { run(2,HEADER+"one\tA\t1\n"); }
    @Test void unknownMethod() throws IOException { run(2,TIED,"--method","guess"); }
    @Test void duplicateVariable() throws IOException { run(2,"id\tgroup\tx\tx\na\tA\t1\t1\n"); }
    @ParameterizedTest
    @ValueSource(strings={"a\tA\t2","a\tB\t0","g\tC\t1","k\tA\tInfinity","k\tA\tNaN","k\tA\t1e-10000","j\tB","k\tB\t0\t1"})
    void invalid(String line) throws IOException { run(2,UNIQUE+line+"\n"); }
}
