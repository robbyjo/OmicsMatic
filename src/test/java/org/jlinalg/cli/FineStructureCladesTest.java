/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class FineStructureCladesTest {
    @TempDir Path dir;

    private int run(String dest, Path tree, Path counts, Path focus) {
        var args = new ArrayList<>(List.of("clade-counts","--tree",tree.toString(),"--counts",counts.toString(),
                "--out",dir.resolve(dest).toString()));
        if (focus != null) args.addAll(List.of("--focus",focus.toString()));
        try (var output = new PrintStream(new ByteArrayOutputStream())) {
            return FineStructureNativeCli.run(args.toArray(String[]::new),output,output);
        }
    }

    @Test void preservesNonfocusCountsAndFindsLowestSharedReportedClade() throws Exception {
        Path tree = Files.writeString(dir.resolve("tree.nwk"),"(('sample group A',B)inner,C,D)root;");
        Path table = Files.writeString(dir.resolve("obs.tsv"),"leaf\tpopulation\tcount\n" +
                "sample group A\tCA\t5\nsample group A\tneighbour\t6\nB\tWA\t4\nC\tother\t3\nD\tother\t1\n");
        Path focus = Files.writeString(dir.resolve("focus.txt"),"CA\nWA\n");
        assertEquals(0,run("fit",tree,table,focus));
        assertEquals(List.of("population\tcount\trequested","CA\t5\ttrue","WA\t4\ttrue","neighbour\t6\tfalse"),
                Files.readAllLines(dir.resolve("fit/focus.tsv")));
        var rows = Files.readAllLines(dir.resolve("fit/clades.tsv"));
        assertTrue(rows.contains("0\t\troot\tsample group A\tD\t4\t19\t9"));
        assertTrue(rows.contains("1\t0\tinner\tsample group A\tB\t2\t15\t9"));
        assertTrue(Files.readAllLines(dir.resolve("fit/results.tsv")).contains("0\tother\t4"));
    }

    @Test void rejectsUnknownMissingDuplicatedAndOverflowingCounts() throws Exception {
        Path tree = Files.writeString(dir.resolve("tree.nwk"),"(A,B);");
        Path counts = dir.resolve("counts.tsv");
        int i=0;
        for (String data : List.of("A\tP\t2\n","A\tP\t2\nB\tP\t1\nC\tP\t1\n",
                "A\tP\t2\nA\tP\t1\nB\tP\t1\n","A\tP\t9223372036854775807\nB\tP\t3\n")) {
            Files.writeString(counts,"leaf\tpopulation\tcount\n"+data);
            String dest = "bad"+i++;
            assertEquals(2,run(dest,tree,counts,null));
            assertTrue(Files.readString(dir.resolve(dest).resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(dir.resolve(dest).resolve("results.tsv")));
        }
        assertEquals(3,run("missing",dir.resolve("absent"),counts,null));
    }
}
