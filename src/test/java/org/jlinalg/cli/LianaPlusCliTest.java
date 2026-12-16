/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LianaPlusCliTest {
    @TempDir Path root;
    private static final String HEADER = "source\ttarget\tligand_complex\treceptor_complex\tlr_means\n";
    private static final String FIRST = "B\tA\tL2\tR2_R3\t0.25\n";
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private int call(String... args) {
        var stream = new PrintStream(log);
        return LianaPlusCli.run(args,stream,stream);
    }
    private Path source(String body) throws IOException {
        return Files.writeString(root.resolve("table.tsv"),HEADER + body);
    }
    @Test void sortsZeroFillsAndKeepsDirection() throws Exception {
        Path src = source(FIRST + "A\tB\tL1\tR1\t2.5\nA\tA\tL2\tR2_R3\t1\n");
        Path out = root.resolve("new");
        String[] args = {"matrix","--interactions",src.toString(),"--out",out.toString()};
        assertEquals(0,call(args),log.toString());
        String expected = "ct\tL1&R1\tL2&R2_R3\nA&A\t0.0\t1.0\nA&B\t2.5\t0.0\nB&A\t0.0\t0.25\n";
        assertEquals(expected,Files.readString(out.resolve("matrix.tsv")));
        assertEquals(2,call(args));
        assertEquals(expected,Files.readString(out.resolve("matrix.tsv")));
    }
    @Test void pythonOrdering() throws Exception {
        var m = LianaPlusCli.pivot(source("\uD83D\uDE00\tB\tL\tR\t1\n\uE000\tB\tL\tR\t2\n"),root,false);
        assertEquals(List.of("\uE000&B","\uD83D\uDE00&B"),m.rows());
    }
    @Test void duplicateKeyFailsWithNoMatrix() throws IOException {
        Path out = root.resolve("dupe");
        assertEquals(2,call("matrix","--interactions",source(FIRST+FIRST).toString(),"--out",out.toString()));
        assertTrue(log.toString().contains("FAIL2"));
        assertFalse(Files.exists(out.resolve("matrix.tsv")));
    }
    @Test void rejectsBadMeansAndIdentifiers() {
        for (String invalid : List.of("","A&B\tC\tD\tE\t0\n","A\tB\t\tR\t0\n",
                "A\tB\tL\tR\tNaN\n","A\tB\tL\tR\t-1\n","A\tB\tL\tR\tInfinity\n"))
            assertThrows(IOException.class,() -> LianaPlusCli.pivot(source(invalid),root,false));
    }
    @Test void missingPythonSkipsWithoutPartialFiles() throws Exception {
        Path out = root.resolve("missing");
        assertEquals(3,call("programs","--python",root.resolve("absent").toString(),
                "--interactions",source(FIRST).toString(),"--out",out.toString()));
        assertTrue(log.toString().contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("matrix.tsv")));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
    }
    @Test void checksInferPairsAndScores() throws IOException {
        var src = root.resolve("i.tsv");
        String table = HEADER.strip() + "\tmagnitude_rank\tspecificity_rank\nA\tEpithelial_stem\tL\tR\t1\t0.3\t0.5\n";
        assertEquals(1,LianaPlusCli.pivot(Files.writeString(src,table),root,true).observations());
        for (String invalid : List.of(table.replace("0.3","2"),table.replace("Epithelial_stem","Other"),table.replace("0.5","NaN")))
            assertThrows(IOException.class,() -> LianaPlusCli.pivot(Files.writeString(src,invalid),root,true));
    }
    @Test void requiresAlignedNonnegativeFactorsAndFullCurve() throws Exception {
        var mat = new LianaPlusCli.Matrix(List.of("a&b"),List.of("x&y"),1);
        var errors = new StringBuilder("k\terror\n");
        for (int k=1; k<=40; k++) errors.append(k).append("\t0.2\n");
        Path path = Files.writeString(root.resolve("errors.tsv"),errors);
        Files.writeString(root.resolve("rank.txt"),"1\n");
        Files.writeString(root.resolve("factor_scores.tsv"),"ct\tFactor1\na&b\t2\n");
        Path loadings = Files.writeString(root.resolve("factor_loadings.tsv"),"lr\tFactor1\nx&y\t0.2\n");
        assertEquals(1,LianaPlusCli.factors(root,mat));
        Files.writeString(path,errors.substring(0,errors.indexOf("40\t")));
        assertThrows(IOException.class,() -> LianaPlusCli.factors(root,mat));
        Files.writeString(path,errors);
        for (String row : List.of("y&x\t1","x&y\t-1","x&y\tNaN","x&y\t0\nx&y\t0")) {
            Files.writeString(loadings,"lr\tFactor1\n"+row+"\n");
            assertThrows(IOException.class,() -> LianaPlusCli.factors(root,mat));
        }
    }
    @Test void usageAndUnsupportedModes() {
        assertEquals(0,call("--help"));
        assertTrue(log.toString().contains("liana-plus infer"));
        assertEquals(2,call("infer","--interactions","wrong"));
        assertEquals(2,call("unknown"));
    }
}
