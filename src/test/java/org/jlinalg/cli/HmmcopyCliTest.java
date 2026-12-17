/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class HmmcopyCliTest {
    @TempDir Path root;

    private Path check(int expected, String data) throws IOException {
        var file = root.resolve("input.tsv");
        var out = root.resolve("output");
        if (data != null) Files.writeString(file,"cell_id\tchr\tstart\tend\tcor_gc\tideal\n" + data);
        var buf = new ByteArrayOutputStream();
        try (var log = new PrintStream(buf)) {
            String[] args = {"fit","--input",file.toString(),"--out",out.toString()};
            assertEquals(expected,HmmcopyCli.run(args,log,log),buf::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(buf.toString().contains(code));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void recalibratesAndRestartsAtChromosomes() throws IOException {
        var b = new StringBuilder();
        for (String chr : List.of("1","2","3")) {
            int state = chr.equals("1") ? 1 : chr.equals("2") ? 2 : 3;
            for (int i=0; i<240; i++) {
                double coverage = state/2.07 + ((i*37+3)%71-35)*.0027;
                b.append("c\t").append(chr).append('\t').append(i*500000+1).append('\t')
                        .append((i+1)*500000).append('\t').append(coverage).append("\tTRUE\n");
            }
        }
        var out = check(0,b.toString());
        var segments = Files.readAllLines(out.resolve("segments.tsv"));
        assertEquals(4,segments.size());
        for (int i=1; i<=3; i++) assertTrue(segments.get(i).startsWith("c\t"+i+"\t1\t120000000\t"+i+"\t"));
        assertEquals(721,Files.readAllLines(out.resolve("bins.tsv")).size());
        var summary = Files.readAllLines(out.resolve("candidates.tsv"));
        assertEquals(7,summary.size());
        assertTrue(summary.get(2).endsWith("\ttrue"));
    }

    @Test void missingTable() throws IOException { check(3,null); }
    @Test void invalidFlag() throws IOException { check(2,"c\t1\t1\t500000\t1\tno\n"); }
    @Test void needEnoughBinsForCalibration() throws IOException {
        check(2,"c\t1\t1\t500000\t1\tTRUE\nc\t1\t500001\t1000000\t1\tTRUE\n");
    }
    @Test void mixedCells() throws IOException {
        check(2,"c\t1\t1\t500000\t1\tTRUE\nd\t1\t500001\t1000000\t1\tTRUE\n");
    }
    @Test void missingIdealCoverage() throws IOException { check(2,"c\t1\t1\t500000\tNA\tTRUE\n"); }
    @Test void repeatedCoordinates() throws IOException {
        check(2,"c\t1\t1\t500000\t1\tTRUE\n".repeat(205));
    }
}
