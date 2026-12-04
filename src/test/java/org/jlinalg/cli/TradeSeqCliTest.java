/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TradeSeqCliTest {
    @TempDir Path dir;
    @Test void emergenceCanSelectTwoRelatedLineagesAndHonorsStrictLimits() throws Exception {
        Path input=dir.resolve("tests.tsv"),out=dir.resolve("selected.tsv");
        Files.writeString(input,"gene\twaldStat\tpvalue\twaldStat_1\tpvalue_1\twaldStat_2\tpvalue_2\twaldStat_3\tpvalue_3\n"+
                "shared\t101\t0\t150\t0\t10\t1\t199\t0\n"+
                "p_boundary\t800\t0.001\t200\t0\t10\t1\t10\t1\n"+
                "w_boundary\t100\t0\t200\t0\t10\t1\t10\t1\n"+
                "missing\t200\t0\t200\t0\tNA\t1\t10\t1\n");
        assertEquals(2,TradeSeqSelection.select(input,out,TradeSeqSelection.Profile.EMERGENCE));
        assertEquals("shared\tlineage1\t101.0",Files.readAllLines(out).get(1));
        assertEquals("shared\tlineage3\t101.0",Files.readAllLines(out).get(2));
    }
    @Test void maleAndFemaleSpatialProfilesUseTheirOwnThresholds() throws Exception {
        Path input=dir.resolve("stats.tsv");
        Files.writeString(input,"gene\twaldStat\tpvalue\tmeanLogFC\nA\t501\t0\t0.4\nB\t80\t0\t1.2\nC\t150\t0\t0.9\n");
        for (String profile:new String[]{"mullerian-axis","wolffian-axis","fallopian-axis"}) {
            Path out=dir.resolve(profile);
            assertEquals(0,TradeSeqCli.run(new String[]{"--profile",profile,"--statistics",input.toString(),"--out",out.toString()},System.out,System.err));
            var lines=Files.readAllLines(out.resolve("results/selected.tsv"));
            assertTrue(lines.get(1).startsWith(profile.startsWith("mull")?"A\t":"C\t"));
            assertEquals(profile.startsWith("wolf")?3:2,lines.size());
        }
    }
    @Test void invalidTablesWithholdResults() throws Exception {
        Path input=dir.resolve("stats.tsv"),out=dir.resolve("failed");
        Files.writeString(input,"gene\twaldStat\tpvalue\nA\t2\t0.5\nA\t1\t0.4\n");
        assertEquals(2,TradeSeqCli.run(new String[]{"--statistics",input.toString(),"--profile","trajectory","--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("results")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("duplicate"));
    }
}
