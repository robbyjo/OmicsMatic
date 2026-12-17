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

class ProteinInferenceCliTest {
    @TempDir Path dir;
    private static final String H = "sample\tpeptide\tproteins\tprecursor\tprecursor_q\tfragment\tarea\n";
    private static final String E = """
            s1\tp1\tB;A\tc1\t.01\tf1\t5.5
            s1\tp1\tA;B\tc1\t0.010\tf2\t4.5
            s1\tp1\tA;B\tc2\t0\tf1\t1
            s1\tp2\tA;B;C;D\tc3\t0\tf1\t7
            s1\tp3\tC\tc4\t0\tf1\t2
            s1\tp4\tA;B\tc5\t0\tf1\t0
            s2\tp4\tB;A\tc5\t0\tf1\t3
            s2\tp5\tC\tc6\t.01000000000000000001\tf1\t5
            """;
    private static final String Q = "sample\tprotein_group\tq\ns1\tB;A\t.01\ns1\tC\t0\ns2\tA;B\t.011\n";
    private static final String D = "sample\tvolume_factor\ns2\t3\ns1\t2\n";

    private Path run(int code,String operation,String input,String... opts) throws IOException {
        Path out = Files.createTempDirectory(dir,"run").resolve("out");
        Path file = out.resolveSibling("data");
        if (input != null) Files.writeString(file,input);
        var args = new ArrayList<>(List.of(operation,"--input",file.toString(),"--out",out.toString()));
        for (int i=0;i<opts.length;i+=2) {
            args.add("--"+opts[i]);
            args.add(opts[i].equals("shared") ? opts[i+1] : Files.writeString(out.resolveSibling(opts[i]),opts[i+1]).toString());
        }
        var log = new ByteArrayOutputStream();
        assertEquals(code,ProteinInferenceCli.run(args.toArray(String[]::new),new PrintStream(log),new PrintStream(log)),log::toString);
        if (code != 0) {
            assertTrue(log.toString().contains(code==3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) { assertEquals(3,files.count()); }
        }
        return out;
    }

    private Path quant(int code,String evidence,String policy,String q,String design) throws IOException {
        return run(code,"quantify",H+evidence,"design",design,"protein-q",q,"shared",policy);
    }

    @Test void greedySubsetAndRequiredQ() throws IOException {
        Path out = run(0,"group",H+E);
        assertEquals("sample\tprotein_group\ns1\tA;B\ns2\tA;B\ns1\tC\n",Files.readString(out.resolve("required-q.tsv")));
        String groups = Files.readString(out.resolve("groups.tsv"));
        assertTrue(groups.contains("D\t1\t0\t0\tfalse\tCOVERED"));
        assertTrue(groups.contains("A;B\t3\t1\t3\tfalse\tSELECTED"));
        assertTrue(groups.contains("C\t2\t2\t1\tfalse\tSELECTED"));
    }

    @Test void sumsAcrossFragmentsAndPrecursorsOnce() throws IOException {
        Path out = quant(0,E,"razor",Q,D);
        assertEquals("Protein IDs\ts2\ts1\nA;B\tNA\t36\nC\tNA\t4\n",Files.readString(out.resolve("protein-groups.tsv")));
        String a = Files.readString(out.resolve("quantities.tsv"));
        assertTrue(a.contains("FAILED_Q"));
        assertTrue(a.contains("UNOBSERVED"));
    }

    @Test void uniqueAndUnknownQ() throws IOException {
        Path out = quant(0,E,"unique",Q.replace(".011","NA"),D);
        assertEquals("Protein IDs\ts2\ts1\nA;B\tNA\t22\nC\tNA\t4\n",Files.readString(out.resolve("protein-groups.tsv")));
        assertTrue(Files.readString(out.resolve("quantities.tsv")).contains("UNKNOWN_Q"));
    }

    @Test void tiesAndReversedRows() throws IOException {
        String equal = E.replace("s1\tp4\tA;B\tc5\t0","s1\tp4\tA;B\tc5\t.2").replace("s2\tp4\tB;A\tc5\t0","s2\tp4\tB;A\tc5\t.2");
        var reversed = new ArrayList<>(equal.lines().toList());
        Collections.reverse(reversed);
        Path a = quant(0,equal,"razor",Q,D);
        Path b = quant(0,String.join("\n",reversed),"razor",Q,D);
        for (String p : List.of("groups","assignments","quantities","protein-groups"))
            assertEquals(Files.readString(a.resolve(p+".tsv")),Files.readString(b.resolve(p+".tsv")));
        assertTrue(Files.readString(a.resolve("assignments.tsv")).contains("\tTIE\n"));
        assertTrue(Files.readString(a.resolve("groups.tsv")).contains("\ttrue\tSELECTED"));
    }

    @Test void failedOwnerNeverTransfersSignal() throws IOException {
        Path out = quant(0,E,"razor",Q.replace("\t.01\n","\t.2\n"),D);
        assertTrue(Files.readString(out.resolve("protein-groups.tsv")).endsWith("A;B\tNA\tNA\nC\tNA\t4\n"));
    }

    @Test void missingFile() throws IOException { run(3,"group",null); }
    @Test void noEvidence() throws IOException { run(2,"group",H); }
    @Test void duplicateFragment() throws IOException { run(2,"group",H+E+E); }
    @Test void inconsistentIdentity() throws IOException { run(2,"group",H+E.replace("c2","c3")); }
    @Test void inconsistentQ() throws IOException { run(2,"group",H+E.replace("0.010\tf2","0.009\tf2")); }
    @Test void inconsistentMapping() throws IOException { run(2,"group",H+E.replace("A;B\tc2","B\tc2")); }
    @Test void missingConfidence() throws IOException { quant(2,E,"razor",Q.split("s2")[0],D); }
    @Test void duplicateConfidence() throws IOException { quant(2,E,"unique",Q+"s1\tA;B\t0\n",D); }
    @Test void mismatchedDesign() throws IOException { quant(2,E,"unique",Q,D.replace("s2","s3")); }
    @Test void badPolicy() throws IOException { quant(2,E,"first",Q,D); }
    @Test void badFactor() throws IOException { quant(2,E,"unique",Q,D.replace("3","0")); }
    @Test void largeResult() throws IOException { quant(2,E,"unique",Q,D.replace("s1\t2","s1\t1e308")); }

    @ParameterizedTest @ValueSource(strings={"-1","NaN","Inf","1e999","1e-999","NA",""})
    void invalidArea(String s) throws IOException { run(2,"group",H+E.replace("5.5",s)); }

    @Test void missingAndMeasuredZeroAreDistinct() throws IOException {
        Path out = quant(0,E.replace("\tf1\t3\n","\tf1\t0\n"),"unique",Q.replace(".011","0"),D);
        assertTrue(Files.readString(out.resolve("protein-groups.tsv")).contains("A;B\t0\t22"));
    }

    @Test void auditRatios() throws IOException {
        Path out = run(0,"ratios","row_id\tfold_change\treported_log2\nr1\t0.25\t-2\nr2\t2\t0\n");
        assertTrue(Files.readString(out.resolve("ratios.tsv")).contains("r1\t0.25\t-2.0\t-2.0\t0.0"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 rows differ"));
    }
    @Test void noLogOfZero() throws IOException {
        run(2,"ratios","row_id\tfold_change\treported_log2\nr1\t0\t-2\n");
    }
}
