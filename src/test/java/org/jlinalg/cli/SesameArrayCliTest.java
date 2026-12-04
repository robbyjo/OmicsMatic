/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SesameArrayCliTest {
    @TempDir Path dir;

    @Test void cohortDecisionUsesAllThreeTailsAndPreservesMissing() throws Exception {
        Path table=dir.resolve("qc.tsv");
        Files.writeString(table,"sample\tnum_na\tmean_intensity\tnum_probes\tnum_nondt\n"+
                "A\t9\t10\t10\t9\nB\t1\t90\t10\t1\nC\t1\t90\t10\tNA\n");
        Path out=dir.resolve("result");
        assertEquals(0,SesameArrayCli.run(new String[]{"--qc-table",table.toString(),"--qc-success","detection","--out",out.toString()},System.out,System.err));
        var decisions=Files.readAllLines(out.resolve("results/decisions.tsv"));
        assertTrue(decisions.get(1).endsWith("\texclude"));
        assertTrue(decisions.get(2).endsWith("\tretain"));
        assertTrue(decisions.get(3).endsWith("\tunassessable"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 samples"));
        assertEquals(2,SesameArrayCli.run(new String[]{"--qc-table",table.toString(),"--qc-success","nonmissing","--out",out.toString()},System.out,System.err));
    }

    @Test void tiesAndIsolatedAbnormalMetricsAreRetained() throws Exception {
        Path table=dir.resolve("qc.tsv"), decision=dir.resolve("decision.tsv");
        Files.writeString(table,"sample\tnum_na\tmean_intensity\tnum_probes\nA\t9\t100\t10\nB\t2\t10\t10\nC\t2\t100\t10\n");
        assertEquals(0,SesameCohortQc.evaluate(table,"nonmissing",decision));
        assertTrue(Files.readAllLines(decision).stream().skip(1).allMatch(s->s.endsWith("\tretain")));
    }

    @Test void missingReferencesSkipAndWithholdOutput() throws Exception {
        Path out=dir.resolve("skip");
        assertEquals(3,SesameArrayCli.run(new String[]{"--samples","unused","--annotations",dir.toString(),"--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("results")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore"));
    }
}
