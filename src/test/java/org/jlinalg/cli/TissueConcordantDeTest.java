/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TissueConcordantDeTest {
    @TempDir Path dir;
    static final String HEADER = "\tSpaGE p\tTangram p\tSpaGE t\tTangram t\n";

    @Test void strictCutoffsAndSignsPreserveSubmittedIds() throws Exception {
        var table = Files.writeString(dir.resolve("tests.tsv"), HEADER +
                "IFIT3\t0\t0.001\t2\t3\n" + "IFIT3\t0.05\t0.001\t2\t3\n" +
                "x\t.01\t.04\t-Inf\t-2\n" + "mixed\t.01\t.02\t4\t-1\n" +
                "zero\t.01\t.03\t0\t0\n" + "absent\tNA\t.03\t1\t2\n");
        var metadata = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        TissueConcordantDe.run(Map.of("input",table.toString()),dir,metadata,warnings);
        var selected = Files.readAllLines(dir.resolve("selected.tsv"));
        assertEquals(3,selected.size());
        assertEquals("IFIT3\tIfit3\t0\t0.001\t2\t3\tUP",selected.get(1));
        assertTrue(selected.get(2).endsWith("\tDOWN"));
        assertEquals(1L,metadata.get("missing_rows"));
        assertEquals(1,warnings.size());
        var all = Files.readAllLines(dir.resolve("results.tsv"));
        assertTrue(all.get(2).endsWith("\tP_THRESHOLD"));
        assertTrue(all.get(4).endsWith("\tDIRECTION"));
        assertTrue(all.get(5).endsWith("\tDIRECTION"));
        assertTrue(all.get(6).endsWith("\tMISSING"));
    }

    @Test void invalidProbabilitiesAndMissingSourceColumnsFail() throws Exception {
        var table = Files.writeString(dir.resolve("tests.tsv"), HEADER + "A\t1.1\t0\t1\t1\n");
        assertThrows(IOException.class,() -> TissueConcordantDe.run(Map.of("input",table.toString()),dir,new HashMap<>(),new ArrayList<>()));
        Files.writeString(table, "gene\tSpaGE p\nA\t.01\n");
        assertThrows(IOException.class,() -> TissueConcordantDe.run(Map.of("input",table.toString()),dir,new HashMap<>(),new ArrayList<>()));
    }
}
