/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class UmiToolsCliTest {
    @TempDir Path work;

    private int collapse(Path table, Path out, int distance) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return UmiToolsCli.run(new String[]{"--method","collapse","--network","cluster","--distance",
            Integer.toString(distance),"--counts",table.toString(),"--out",out.toString()},stream,stream);
    }

    @Test void transitiveGroupsRetainCountsAndExposeTies() throws Exception {
        Path input=work.resolve("counts.tsv");
        Files.writeString(input,"barcode\tcount\nAAAAAA\t6\nAACCAA\t2\nCCCCAA\t6\nTTTTTT\t1\n");
        Path out=work.resolve("out");
        assertEquals(0,collapse(input,out,2));
        var lines=Files.readAllLines(out.resolve("groups.tsv"));
        assertEquals(5,lines.size());
        assertTrue(lines.contains("CCCCAA\t6\tAAAAAA\t14\t2"));
        assertTrue(lines.contains("AACCAA\t2\tAAAAAA\t14\t2"));
        assertTrue(lines.contains("TTTTTT\t1\tTTTTTT\t1\t1"));
        assertEquals(2,collapse(input,out,0));
        assertEquals(lines,Files.readAllLines(out.resolve("groups.tsv")));
    }

    @Test void malformedCountsLengthsAndOverflowWithholdResults() throws Exception {
        for (var fixture:Map.of("length","AC\t2\nAAA\t2","negative","AC\t-1","duplicate","AC\t1\nAC\t2",
                "overflow","AA\t9223372036854775807\nAC\t1").entrySet()) {
            Path t=work.resolve(fixture.getKey()+".tsv"),out=work.resolve(fixture.getKey());
            Files.writeString(t,"barcode\tcount\n"+fixture.getValue()+"\n");
            assertEquals(2,collapse(t,out,1));
            assertFalse(Files.exists(out.resolve("groups.tsv")));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        }
    }
}
