/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MajiqCliTest {
    @TempDir Path root;
    private int extract(String input,String output) throws Exception {
        Path file=Files.writeString(root.resolve(output+".tsv"),input);
        return MajiqCli.run(new String[]{"--method","introns","--input",file.toString(),"--out",root.resolve(output).toString()},System.out,System.err);
    }
    private static final String HEADER="seqid\tstart\tend\tstrand\tgene_id\tis_intron\tA raw_psi_mean\tA PSI\n";

    @Test void preservesPairedAlternativesAndSamplePriority() throws Exception {
        assertEquals(0,extract(HEADER+"chr1\t1;2\t3;4\t+\tENSG1.8\tfalse;true\t0.8;0.2\t0.1;0.9\n","ok"));
        var rows=Files.readAllLines(root.resolve("ok/results/retained-introns.tsv"));
        assertEquals(2,rows.size());
        assertEquals("IR:ENSG1:chr1:2:4:+:0\t0\tchr1\t2\t4\t+\tENSG1.8\tENSG1\t0.2",rows.get(1));
    }
    @Test void inconsistentAlternativesFailAndEmptyOutputWarns() throws Exception {
        assertEquals(2,extract(HEADER+"chr1\t1;2\t3;4;5\t+\tG\ttrue\t0.5\t0.5\n","bad"));
        assertFalse(Files.exists(root.resolve("bad/results")));
        assertTrue(Files.readString(root.resolve("bad/WARNINGS.md")).contains("semicolon"));
        assertEquals(0,extract(HEADER,"empty"));
        assertTrue(Files.readString(root.resolve("empty/WARNINGS.md")).contains("No retained-intron"));
    }
    @Test void missingRuntimeProducesSkipAndNoResult() throws Exception {
        assertEquals(3,MajiqCli.run(new String[]{"--method","psi","--home",root.resolve("missing").toString(),"--out",root.resolve("skip").toString()},System.out,System.err));
        assertFalse(Files.exists(root.resolve("skip/results")));
        assertTrue(Files.readString(root.resolve("skip/WARNINGS.md")).contains("registered upstream download"));
    }
    @Test void coverageCheckRejectsAnEntirelyMissingSample() throws Exception {
        Path psi=Files.writeString(root.resolve("psi.tsv"),"A raw_coverage\tA raw_psi_mean\n12\tNaN\n");
        assertThrows(java.io.IOException.class,()->MajiqCli.checkCoverage(psi,java.util.List.of("A")));
    }
}
