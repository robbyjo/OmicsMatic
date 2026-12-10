/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FameAnnotationsCliTest {
    @TempDir Path tmp;

    private int run(String name, String bim, String assignments) throws Exception {
        Path input = Files.writeString(tmp.resolve("panel.bim"), bim);
        var opts = new ArrayList<>(List.of("--bim", input.toString(), "--out", tmp.resolve(name).toString()));
        if (assignments != null) {
            var keyed = Files.writeString(tmp.resolve("keyed.tsv"), assignments);
            opts.addAll(List.of("--assignments", keyed.toString()));
        }
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return FameAnnotationsCli.run(opts.toArray(String[]::new), sink, sink);
        }
    }

    private static final String BIM = "1 z 0 4 A T\n1 a 0 6 G C\n2 b 0 9 C T\n";

    @Test void reorderedAssignmentsProduceOneHotMatrixInBimOrder() throws Exception {
        assertEquals(0, run("multi", BIM, "variant bin\na 0\nb 1\nz 2\n"));
        assertEquals("0 0 1\n1 0 0\n0 1 0\n", Files.readString(tmp.resolve("multi/annotations.txt")));
        assertEquals(List.of("bin\tvariants", "0\t1", "1\t1", "2\t1"), Files.readAllLines(tmp.resolve("multi/bins.tsv")));
    }

    @Test void defaultSingleBinMatchesAKeyedSingleBin() throws Exception {
        assertEquals(0, run("default", BIM, null));
        assertEquals(0, run("keyed", BIM, "variant bin\nb 0\nz 0\na 0\n"));
        assertEquals("1\n1\n1\n", Files.readString(tmp.resolve("default/annotations.txt")));
        assertEquals(-1, Files.mismatch(tmp.resolve("default/annotations.txt"), tmp.resolve("keyed/annotations.txt")));
    }

    @Test void missingExtraDuplicateAndEmptyBinsDoNotPublishAMatrix() throws Exception {
        String[] rows = {"z 0\na 0\n", "z 0\na 0\nb 0\nw 1\n", "z 0\na 1\nb 1\na 1\n", "z 0\na 2\nb 2\n",
                         "z -1\na 0\nb 0\n", "z test\na 0\nb 0\n"};
        String[] expected = {"Missing assignment", "absent from BIM", "Duplicate bin assignment", "skipped bins",
                             "Negative bin", "Invalid integer bin"};
        for (int i = 0; i < rows.length; i++) {
            String out = "bad-" + i;
            assertEquals(2, run(out, BIM, "variant bin\n" + rows[i]));
            assertTrue(Files.readString(tmp.resolve(out + "/WARNINGS.md")).contains(expected[i]));
            assertFalse(Files.exists(tmp.resolve(out + "/annotations.txt")));
        }
    }

    @Test void anAmbiguousBimOrUnrecognizedHeaderFails() throws Exception {
        assertEquals(2, run("dup", BIM + "3 a 0 20 A G\n", null));
        assertTrue(Files.readString(tmp.resolve("dup/WARNINGS.md")).contains("Duplicate BIM variant ID a"));
        assertEquals(2, run("header", BIM, "marker bins\na 1\n"));
        assertFalse(Files.exists(tmp.resolve("header/bins.tsv")));
    }
}
