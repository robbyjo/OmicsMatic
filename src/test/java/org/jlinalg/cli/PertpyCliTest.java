/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PertpyCliTest {
    @TempDir Path root;
    private Path file(String s) throws IOException {
        return Files.writeString(root.resolve("data.tsv"),s);
    }
    private Path run(int expected, String... args) throws Exception {
        Path out=root.resolve("result");
        var argv=new ArrayList<>(Arrays.asList(args));
        argv.addAll(List.of("--out",out.toString()));
        try (var p=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(expected,PertpyCli.run(argv.toArray(String[]::new),p,p));
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected==2 ? "FAIL2" : "SKIP3"));
            assertFalse(Files.exists(out.resolve("consensus.tsv")));
            assertFalse(Files.exists(out.resolve("effects.tsv")));
        }
        return out;
    }
    private static final String HEADER="cell_type\tcovariate\tvotes\n";
    private static final String GRID="reference\tcell_type\tcovariate\tparameter\tlog2_fold_change\n"
            +"A\tA\tx\t0\t99\nA\tB\tx\t1\t4\nA\tC\tx\t-1\t-1\n"
            +"B\tA\tx\t0\t88\nB\tB\tx\t0\t66\nB\tC\tx\t-1\t-5\n"
            +"C\tA\tx\t0\t99\nC\tB\tx\t0\t77\nC\tC\tx\t0\t99\n";

    @Test void contributingEffectsOnly() throws Exception {
        Path out=run(0,"consensus","--effects",file(GRID).toString());
        try (var t=AnalysisFileSupport.open(out.resolve("consensus.tsv"),"log2_fold_change")) {
            var r=t.getRecords();
            assertEquals(3,r.size());
            assertEquals("0.0",r.get(0).get("log2_fold_change"));
            assertEquals("1",r.get(1).get("votes"));
            assertEquals("0.0",r.get(1).get("log2_fold_change"));
            assertEquals("true",r.get(2).get("credible"));
            assertEquals(-3,Double.parseDouble(r.get(2).get("log2_fold_change")));
        }
    }
    @Test void strictMajority() throws Exception {
        Path f=file(HEADER+"A\ty\t2\nB\ty\t3\nC\ty\t0\nD\ty\t1\n");
        Path out=run(0,"votes","--votes",f.toString());
        try (var t=AnalysisFileSupport.open(out.resolve("consensus.tsv"),"credible")) {
            assertFalse(t.getHeaderMap().containsKey("log2_fold_change"));
            var r=t.getRecords();
            assertEquals("false",r.get(0).get("credible"));
            assertEquals("true",r.get(1).get("credible"));
        }
    }
    @Test void missingReference() throws Exception {
        run(2,"consensus","--effects",file(GRID.replace("C\tA\tx\t0\t99\n","")).toString());
    }
    @Test void invalidSelfVote() throws Exception {
        run(2,"consensus","--effects",file(GRID.replace("A\tA\tx\t0","A\tA\tx\t2")).toString());
    }
    @Test void duplicateReference() throws Exception {
        run(2,"consensus","--effects",file(GRID+"B\tC\tx\t1\t5\n").toString());
    }
    @Test void finiteRequired() throws Exception {
        run(2,"consensus","--effects",file(GRID.replace("88","NaN")).toString());
    }
    @Test void incompleteGrid() throws Exception {
        run(2,"votes","--votes",file(HEADER+"a\tx\t0\nb\ty\t1\n").toString());
    }
    @Test void impossibleTally() throws Exception {
        run(2,"votes","--votes",file(HEADER+"a\tx\t2\nb\tx\t0\n").toString());
    }
    @Test void invalidTargetAcceptance() throws Exception {
        run(2,"fit","--target-accept","1");
    }
    @Test void skippedEngine() throws Exception {
        run(3,"fit","--python",root.resolve("missing.exe").toString());
    }
    @Test void skippedData() throws Exception {
        run(3,"votes","--votes",root.resolve("missing.tsv").toString());
    }
}
