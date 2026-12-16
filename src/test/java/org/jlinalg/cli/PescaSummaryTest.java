/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PescaSummaryTest {
    @TempDir Path dir;

    @Test void preservesPublishedIdentitiesTiesMissingCellsAndRoundedSums() throws Exception {
        String h = "lead\tproxy\talleles\teas\teur\tboth\tflag";
        Path in = dir.resolve("posterior.tsv");
        String row = "l1\ts1\t(A/G)\t0\t0.0898\t0.910243\t1";
        Files.write(in, List.of(h, row, row, "l2\ts2\t(T/C)\t0\t0.4\t0.4\t0",
                "l2\ts3\t(A/T)\t0\t0\t0\t", "l3\ts4\t(A/C)\t0.8\t0.1\t0.01\t1",
                "l4\t.\t(C/G)\tNA\t0.02\t0.1\t0"));
        Path out = dir.resolve("result");
        int code = PescaSummary.run(new String[]{"summarize","--input",in.toString(),"--out",out.toString(),
                "--snp-column","proxy","--pop1-column","eas","--pop2-column","eur",
                "--shared-column","both","--flag-column","flag"}, System.out, System.err);
        assertEquals(0, code);
        var lines = Files.readAllLines(out.resolve("posterior.tsv"));
        assertEquals(row + "\t1\tshared_higher\t1.000043\t0.000043\tmatch", lines.get(1));
        assertEquals(lines.get(1), lines.get(2));
        assertTrue(lines.get(3).endsWith("\t0\ttied_with_largest_specific\t0.8\t0\tmatch"));
        assertTrue(lines.get(4).endsWith("\t0\tall_zero\t0\t0\tunreported"));
        assertTrue(lines.get(5).endsWith("\t0\tspecific_higher\t0.91\t0\tmismatch"));
        assertTrue(lines.get(6).endsWith("\tNA\tmissing_probability\tNA\tNA\tunassessable"));
        var summary = Files.readAllLines(out.resolve("summary.tsv"));
        assertTrue(summary.containsAll(List.of("rows\t6","distinct_snps\t4","repeated_snp_rows\t1",
                "missing_snp_rows\t1","flag_unassessable\t1","sum_over_one\t2","maximum_excess_over_one\t0.000043")));
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
    }

    @Test void catchesInvalidInputTransactionallyAndAcceptsUnflaggedNormalizedTsv() throws Exception {
        String h = "SNP\tpop1_only\tpop2_only\tshared\n";
        int run = 0;
        for (String bad : List.of("x\t0\tNaN\t.1\n", "x\t0\t1.01\t0\n", "x\t0\t0\n",
                "x\t0\t0\t-.01\n")) {
            Path in = dir.resolve("bad" + run + ".tsv"), out = dir.resolve("out" + run++);
            Files.writeString(in, h + "first\t0\t0\t1\n" + bad);
            assertEquals(2, PescaSummary.run(new String[]{"summarize","--input",in.toString(),"--out",out.toString()}, System.out, System.err));
            assertFalse(Files.exists(out.resolve("posterior.tsv")));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        }
        Path in = dir.resolve("normal.tsv"), out = dir.resolve("good");
        Files.writeString(in, h + "id\t.05\t0.22\t0.01\n");
        assertEquals(0, PescaSummary.run(new String[]{"summarize","--input",in.toString(),"--out",out.toString()}, System.out, System.err));
        assertTrue(Files.readAllLines(out.resolve("posterior.tsv")).get(1).endsWith("\t0\tspecific_higher\t0.28\t0\tnot_supplied"));
    }
}
