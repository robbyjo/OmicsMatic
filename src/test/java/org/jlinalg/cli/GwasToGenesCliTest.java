/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GwasToGenesCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, GwasToGenesCli.run(options.toArray(String[]::new),log,log), bytes::toString);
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

    private Path assign(int code, String genes, String signals) throws Exception {
        var g = Files.writeString(dir.resolve("g"),"stratum\tgene\tscore\tn_sources\tpercentile\tsignals\n"+genes);
        var s = Files.writeString(dir.resolve("s"),"stratum\tsignal\n"+signals);
        return check(code,"assign","--genes",g.toString(),"--signals",s.toString());
    }
    private Path score(int code, String body) throws Exception {
        var t = Files.writeString(dir.resolve("t"),
                "stratum\tgene\tsignal\tchr\tstart\tend\tpos\tld_bp\tclosest\teqtl\teqtl_independent\t"
                +"pqtl\tpqtl_independent\tmagma_fdr\tcoding\tabc\tpops\n"+body);
        return check(code,"score","--evidence",t.toString());
    }
    private static final String ROW = "A\tG\tx\t1\t20\t100\t500100\t10\t1\tboth\t1\tsmr\t0\t.05\tbenign\t1\t1\n";
    @Test void strictFdrAndInclusiveDistance() throws Exception {
        Path result = score(0,ROW+ROW.replace("\tx\t","\ty\t").replace("500100","500101"));
        assertTrue(Files.readString(result.resolve("pairs.tsv")).contains("x\t8.0\t6\t"));
        assertTrue(Files.readString(result.resolve("excluded.tsv")).contains("y\tOUTSIDE_ENDPOINT_WINDOW"));
    }
    @Test void independentNeedsEvidence() throws Exception {
        score(2,ROW.replace("both","none"));
    }
    @Test void disallowDuplicate() throws Exception { score(2,ROW+ROW); }
    @Test void disallowChangedGene() throws Exception {
        score(2,ROW+ROW.replace("\tx\t","\ty\t").replace("\t20\t","\t30\t"));
    }
    @Test void negativeScoresAreEligibleAndNoFallbackAcrossStrata() throws Exception {
        Path result = assign(0,"A\tG\t-1\t1\t100\tx\nA\tH\t-2\t4\t50\tx\n","A\tx\nB\tx\n");
        assertEquals(1,Files.readAllLines(result.resolve("genes-selected.tsv")).size());
        assertTrue(Files.readString(result.resolve("unassigned.tsv")).contains("B\tx"));
    }
    @Test void repeatedLinkNeverDisplacesAnotherGene() throws Exception {
        Path result = assign(0,"A\tG\t1\t2\t98\tx,x\nA\tH\t0\t4\t97\tx\nB\tG\t2\t3\t99\tx\n","A\tx\nB\tx\n");
        assertTrue(Files.readString(result.resolve("top.tsv")).contains("A\tx\t2\tH"));
        assertTrue(Files.readString(result.resolve("genes-selected.tsv")).contains("G\t2"));
    }
    @Test void tieResolvedByGene() throws Exception {
        var result = assign(0,"A\tZ\t2\t2\t98\tx\nA\tA\t2\t2\t98\tx\n","A\tx\n");
        assertTrue(Files.readString(result.resolve("top.tsv")).contains("A\tx\t1\tA"));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("equal scores"));
    }
    @Test void rejectDuplicateDiscovery() throws Exception {
        assign(2,"A\tA\t0\t1\t1\tx\n","A\tx\nA\tx\n");
    }
    @Test void badData() throws Exception { assign(2,"A\tA\tNaN\t1\t1\tx\n","A\tx\n"); }
    @Test void unavailable() throws Exception { check(3,"score","--evidence",dir.resolve("absent").toString()); }
}
