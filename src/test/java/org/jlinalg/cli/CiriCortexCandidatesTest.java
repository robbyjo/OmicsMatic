/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CiriCortexCandidatesTest {
    @TempDir Path dir;
    private static final String HEADER="circRNA_ID\tchr\tcircRNA_start\tcircRNA_end\t#junction_reads\tjunction_reads_ratio\tstrand\n";
    private int run(String content,String out)throws Exception {
        Path source=Files.writeString(dir.resolve("calls"),HEADER+content);
        return CiriCortexCandidates.run(new String[]{"--ciri2",source.toString(),"--out",dir.resolve(out).toString()},System.out,System.err);
    }
    @Test void inclusiveBoundariesAndOneBasedPositionsArePreserved() throws Exception {
        String pass="id\tchr1\t1\t100\t2\t0.050\t-\n";
        assertEquals(0,run("low\tchr1\t8\t90\t1\t0.9\t+\n"+pass+"frac\tchr1\t6\t20\t9\t0.049\t+\n"+pass,"out"));
        assertEquals("chr1\t1\t100\tid\t1\t-\n".repeat(2),Files.readString(dir.resolve("out/candidates.bed")));
    }
    @Test void emptyAndInvalidEvidenceAreDistinguished() throws Exception {
        assertEquals(0,run("","empty"));
        assertEquals(0,Files.size(dir.resolve("empty/candidates.bed")));
        assertNotEquals(0,run("id\t1\t1\t30\t2\tNaN\t+\n","bad"));
    }
}
