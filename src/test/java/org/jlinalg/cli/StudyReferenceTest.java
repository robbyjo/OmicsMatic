/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyReferenceTest {
    @TempDir Path tmp;
    Path dest;

    private int invoke(String op, String data, String... opts) throws IOException {
        Path pin = Files.createTempFile(tmp,"input",".tsv");
        Files.writeString(pin,data.replace('|','\t').replace(';','\n'));
        dest = tmp.resolve(UUID.randomUUID().toString());
        var cmd = new ArrayList<>(List.of(op,"--input",pin.toString(),"--out",dest.toString()));
        cmd.addAll(List.of(opts));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return StudyStatsCli.run(cmd.toArray(String[]::new),sink,sink);
        }
    }

    @Test void windowsAndLastSingleton() throws Exception {
        String x = "variant|a|b|c|d;v1|0|2|0|2;v2|2|0|2|0;v3|0|0|1|1;";
        assertEquals(0,invoke("eigenmt",x,"--window","2"));
        assertTrue(Files.readString(dest.resolve("results.tsv")).contains("3\t4\t2\n"));
        assertEquals(3,Files.readAllLines(dest.resolve("windows.tsv")).size());
        assertEquals(0,invoke("eigenmt",x,"--window","1"));
        assertTrue(Files.readString(dest.resolve("results.tsv")).contains("3\t4\t3\n"));
    }

    @Test void invariantInvalidOrRepeatedDosageFails() throws Exception {
        String h="variant|a|b;";
        for (String rows : List.of("v|1|1;","v|0|3;","v|0|NA;","v|1|2;v|0|1;","v|0;",""))
            assertEquals(2,invoke("eigenmt",h+rows));
        assertEquals(2,invoke("eigenmt",h+"v|0|2;","--variance","1.1"));
    }

    @Test void rosterAndThirdDegree() throws Exception {
        Path roster = Files.writeString(tmp.resolve("samples"),"id\na\nb\nc\nd\ne\n");
        String pairs="id1|id2|degree;a|b|3;c|b|2;a|d|4;d|b|1;";
        assertEquals(0,invoke("unrelated",pairs,"--roster",roster.toString(),"--degree","3"));
        var rows = Files.readAllLines(dest.resolve("results.tsv"));
        assertEquals(4,rows.stream().filter(l -> l.contains("\ttrue\t")).count());
        assertTrue(rows.contains("b\tfalse\t3"));
        assertTrue(rows.contains("e\ttrue\t0"));
        assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        assertEquals(0,invoke("unrelated","id1|id2|relatedness;a|b|0.1;b|c|0.11;",
                "--roster",roster.toString(),"--threshold","0.1"));
        assertTrue(Files.readString(dest.resolve("results.tsv")).contains("a\ttrue\t0"));
        assertEquals(2,invoke("unrelated",pairs+"a|f|1;","--roster",roster.toString(),"--degree","3"));
        assertEquals(3,invoke("unrelated",pairs,"--roster",tmp.resolve("absent").toString(),"--degree","3"));
    }

    @Test void everyGraphOfOrderFiveAgreesWithExhaustiveSearch() throws Exception {
        for (int mask=0; mask<1024; mask++) {
            int[] neighbors = new int[5];
            int edge=1;
            for (int a=0; a<5; a++) for (int b=0; b<a; b++) {
                if ((edge & mask)!=0) {
                    neighbors[a] |= 1<<b;
                    neighbors[b] |= 1<<a;
                }
                edge <<= 1;
            }
            int[][] graph = Arrays.stream(neighbors).mapToObj(x -> BitSet.valueOf(new long[]{x}).stream().toArray())
                    .toArray(int[][]::new);
            int best=0;
            for (int s=0; s<32; s++) {
                boolean valid=true;
                for (int a=0; a<5; a++) if ((s & (1<<a))!=0 && (s & neighbors[a])!=0) valid=false;
                if (valid) best=Math.max(best,Integer.bitCount(s));
            }
            var result = StudyUnrelated.solve(graph,new long[]{100});
            assertEquals(best,result.cardinality());
            for (int a=0; a<5; a++) if (result.get(a))
                for (int b : graph[a]) assertFalse(result.get(b));
        }
        int[][] triangle={{1,2},{0,2},{0,1}};
        assertThrows(IOException.class,() -> StudyUnrelated.solve(triangle,new long[]{1}));
    }

    @Test void minimumThenBh() throws Exception {
        String data = "gene|variant|nominal_p|effective_tests;A|v1|0.05|2;A|v2|0.01|2;"
                + "B|v1|0.03|1;B|v2|0.03|1;C|v1|0.8|2;C|v2|0.9|2;";
        assertEquals(0,invoke("eigenmt-adjust",data));
        var lines = Files.readAllLines(dest.resolve("results.tsv"));
        assertEquals(4,lines.size());
        assertEquals("A\tv2\t0.01\t2\t0.02\t0.045",lines.get(1));
        assertEquals("B\tv1\t0.03\t1\t0.03\t0.045",lines.get(2));
        assertTrue(lines.get(3).endsWith("\t1.0\t1.0"));
        assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        assertEquals(2,invoke("eigenmt-adjust",data+"C|v3|0.02|3;"));
    }
}
