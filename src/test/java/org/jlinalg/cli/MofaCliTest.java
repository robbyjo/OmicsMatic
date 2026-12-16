/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MofaCliTest {
    @TempDir Path dir;
    private static final String HEADER = "view\tfeature\tB\tA\tC\tD\tE\tF\n";
    private static final String DATA = HEADER +
            "RNA\tx\t2\t1\t3\t4\t5\t6\nRNA\ty\t1\t10\t3\t4\t5\t6\nRNA\tz\t6\t5\t4\t3\t2\t1\n" +
            "ATAC\tx\tNA\t1\t4\t4\t5\t6\nATAC\tw\tNA\t8\t3\t4\t5\t6\n";

    private Path check(String data, boolean fit, int status) throws Exception {
        Path m = Files.writeString(dir.resolve("meta.tsv"),
                "sample\tcondition\texperiment\nA\tA\t1\nB\tB\t1\nC\tA\t1\nD\tB\t2\nE\tA\t2\nF\tB\t2\n");
        Path x = Files.writeString(dir.resolve("x.tsv"),data);
        Path out = dir.resolve("results");
        var args = new ArrayList<>(List.of(fit ? "fit" : "prepare","--input",x.toString(),"--samples",m.toString(),
                "--out",out.toString()));
        args.addAll(fit ? List.of("--python",dir.resolve("absent").toString()) : List.of("--top","1"));
        var buffer = new ByteArrayOutputStream();
        try (var s = new PrintStream(buffer)) {
            assertEquals(status,MofaCli.run(args.toArray(String[]::new),s,s),buffer::toString);
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        if (status!=0) {
            assertTrue(buffer.toString().contains(status==2 ? "FAIL2" : "SKIP3"));
            assertFalse(Files.exists(out.resolve("selected.tsv")));
        }
        return out;
    }

    @Test void selectsWithinViewAndPairsById() throws Exception {
        var out = check(DATA,false,0);
        var selected = Files.readAllLines(out.resolve("selected.tsv"));
        assertEquals(3,selected.size());
        assertTrue(selected.get(0).endsWith("\tA\tB\tC\tD\tE\tF"));
        assertTrue(selected.get(1).startsWith("RNA\ty\t"));
        assertTrue(selected.get(1).contains("\t10.0\t1.0\t"));
        assertTrue(selected.get(2).contains("\t8.0\tNA\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("missing view/sample"));
    }

    @Test void rejectsPartialReplicate() throws Exception { check(DATA.replace("NA\t1","2\t1"),false,2); }
    @Test void rejectsDuplicate() throws Exception { check(DATA.replace("RNA\ty","RNA\tx"),false,2); }
    @Test void rejectsUnmatchedId() throws Exception { check(DATA.replace("B\tA","B\tV"),false,2); }
    @Test void skipsMissingProvider() throws Exception { check(DATA,true,3); }
}
