/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class LipidHeatmapCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, LipidHeatmapCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private void run(int expected, String rows) throws Exception {
        Path input = Files.writeString(dir.resolve("in.tsv"),"SNP\tApoB\tIDL-P\n" + rows);
        check(expected,"cluster","--input",input.toString(),"--rscript",dir.resolve("missing").toString());
    }
    @Test void zeroOrientation() throws Exception { run(2,"a\t0\t4\nb\t1\t3\n"); }
    @Test void requireCompleteBetas() throws Exception { run(2,"a\t-1\tNA\nb\t1\t3\n"); }
    @Test void rejectDuplicates() throws Exception { run(2,"a\t1\t4\na\t1\t3\n"); }
    @Test void missingProvider() throws Exception { run(3,"a\t-1\t4\nb\t1\t3\n"); }
}
