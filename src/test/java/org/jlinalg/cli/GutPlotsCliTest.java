/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GutPlotsCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, GutPlotsCli.run(options.toArray(String[]::new),log,log), bytes::toString);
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

    private void plot(int rc, String op, String input, String exe) throws Exception {
        var data = Files.writeString(dir.resolve("in.tsv"),input);
        check(rc,op,"--input",data.toString(),exe,dir.resolve("missing").toString());
    }

    @Test void absentProvider() throws Exception {
        plot(3,"variance","cell_type\tsampleID\toverall\nA\t399\t0.2\n","--python");
    }

    @Test void invalidCorrelation() throws Exception {
        plot(2,"correlations","gene\tx\tcorr\thighlight\nG\t1\t1.1\tyes\n","--rscript");
    }

    @Test void noSignificantRows() throws Exception {
        var data = Files.writeString(dir.resolve("in.tsv"),
                "gene\tcell_type\ttype\tpadj\tlog2FoldChange\nG\tA\tAll_celltypes\t0.05\t-0.5\n");
        var pairs = Files.writeString(dir.resolve("pairs.tsv"),"source\ttarget\nA\tB\n");
        check(2,"deg","--input",data.toString(),"--pairs",pairs.toString(),"--python","missing");
    }

    @Test void duplicateLabel() throws Exception {
        plot(2,"variance","cell_type\tsampleID\toverall\nA\t1\t0.2\nA\t2\t0.4\n","--python");
    }
}
