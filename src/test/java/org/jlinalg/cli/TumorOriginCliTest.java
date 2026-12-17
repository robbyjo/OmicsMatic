/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class TumorOriginCliTest {
    @TempDir Path dir;
    static final String HEADER="id\talt_count\tdepth\tpurity\ttotal_cn\tminor_cn\tvariant_cn\tdbsnp_germline\texac_count\n";
    Path run(int expected, String text) throws IOException {
        Path input=dir.resolve("input"),out=dir.resolve("out");
        if (text!=null) Files.writeString(input,HEADER+text.replace(' ','\t')+"\n");
        var log=new ByteArrayOutputStream();
        try (var s=new PrintStream(log)) {
            assertEquals(expected,TumorOriginCli.run(new String[]{"assess","--input",input.toString(),
                    "--out",out.toString()},s,s),log::toString);
        }
        if (expected!=0) {
            assertTrue(log.toString().contains(expected==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("assessments.tsv")));
            assertFalse(Files.exists(out.resolve("hypotheses.tsv")));
        }
        return out;
    }
    String[] first(String row) throws IOException {
        return Files.readAllLines(run(0,row).resolve("assessments.tsv")).get(1).split("\t");
    }
    @Test void exactTails() {
        assertEquals(2.0/1024,TumorOriginCli.probability(0,10,0.5),1e-15);
        assertEquals(22.0/1024,TumorOriginCli.probability(9,10,0.5),1e-15);
        assertEquals(1,TumorOriginCli.probability(5,10,0.5));
        assertEquals(0,TumorOriginCli.probability(8,10,1));
        assertEquals(1,TumorOriginCli.probability(0,10,0));
        assertEquals(0.01,TumorOriginCli.probability(2,2,0.1),1e-15);
    }
    @Test void boundaryAlpha() throws IOException {
        // With two observations, P(X=2 | p=0.1) is exactly 0.01.
        assertEquals("germline",first("r 2 2 0.2 2 1 1 0 0")[5]);
    }
    @Test void somatic() throws IOException {
        var r=first("r 250 1000 0.5 2 1 NA 0 2");
        assertEquals("somatic",r[5]);
        assertEquals("retain",r[9]);
    }
    @Test void independentExclusions() throws IOException {
        var r=first("r 500 1000 0.5 2 1 1 1 3");
        assertEquals("germline",r[5]);
        assertEquals("exclude",r[9]);
        assertEquals("predicted_germline,known_dbsnp_germline,exac_gt_2",r[10]);
    }
    @Test void exacBoundary() throws IOException { assertEquals("exclude",first("r 250 1000 .5 2 1 1 0 3")[9]); }
    @Test void annotationUnknown() throws IOException { assertEquals("review",first("r 250 1000 .5 2 1 1 NA 2")[9]); }
    @Test void explicitFlagOverridesAmbiguity() throws IOException { assertEquals("exclude",first("r 3 10 .95 2 1 1 1 NA")[9]); }
    @Test void purityCutoff() throws IOException { assertEquals("ambiguous",first("r 5 1000 0.20 2 1 1 0 2")[5]); }
    @Test void subclonal() throws IOException { assertEquals("subclonal_somatic",first("r 5 1000 0.21 2 1 1 0 2")[5]); }
    @Test void exactFractionBoundary() throws IOException { assertEquals("ambiguous",first("r 200 1000 .6 2 1 1 0 2")[5]); }
    @Test void both() throws IOException { assertEquals("both_compatible",first("r 4 10 .8 2 1 1 0 2")[6]); }
    @Test void noNormal() throws IOException { assertEquals("no_normal_component",first("r 5 1000 1 2 1 1 0 2")[6]); }
    @Test void noTumor() throws IOException { assertEquals("no_tumor",first("r 5 1000 0 2 1 1 0 2")[6]); }
    @Test void noObservation() throws IOException { assertEquals("no_alternate_observations",first("r 0 1000 .5 2 1 1 0 2")[6]); }
    @Test void twoStates() throws IOException {
        Path out=run(0,"r 500 1000 .5 2 0 NA 0 1");
        var rows=Files.readAllLines(out.resolve("hypotheses.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("r\t0\t0.0\t0.25\t"));
        assertTrue(rows.get(2).startsWith("r\t2\t0.5\t0.75\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("sensitivity"));
    }
    @Test void missingFile() throws IOException { run(3,null); }
    @Test void duplicate() throws IOException { run(2,"r 4 10 .5 2 1 1 1 0\nr 5 10 .5 2 1 1 1 0"); }
    @ParameterizedTest
    @ValueSource(strings={"r 11 10 .7 2 1 1 0 0","r 1 10 NaN 2 1 1 0 0","r 1 10 .4 0 0 0 0 0",
            "r 1 10 .4 2 2 2 0 0","r 1 10 .4 3 1 3 0 0","r 1 10 .4 3 1 1 2 0","r 1 10 .4 3 1 1 1 -1"})
    void malformed(String row) throws IOException { run(2,row); }
}
