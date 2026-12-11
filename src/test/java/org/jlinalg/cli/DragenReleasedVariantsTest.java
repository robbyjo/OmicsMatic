/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DragenReleasedVariantsTest {
    @TempDir Path root;
    private final PrintStream quiet = new PrintStream(new ByteArrayOutputStream());
    private static final String CP = "CHROM\tPOS (hg38)\tREF\tALT\tGene\tmax_AF\tCohort\tvariant.class.denovolyzeR\n";
    private static final String VWS = "CHR\tPOS (hg38)\tREF\tALT\tSYMBOL\tgnomAD_max\tInheritance\tAminoAcid\n";

    private int run(String study, Path path, String destination) {
        return DragenReleasedVariants.run(new String[]{"--study",study,"--input",path.toString(),"--out",
                root.resolve(destination).toString()},quiet,quiet);
    }

    @Test void classifiesStrictBoundariesAndRetainsDuplicateAllelesAndMissingFrequencies() throws Exception {
        Path input = root.resolve("cp.tsv");
        Files.writeString(input, "Table S4: coding variants\n" + CP +
                "chr1\t10\tA\tC\tA\t0\tCP\tmis\nchr1\t10\tA\tC\tA\t0.001\tDDD\tmis\n" +
                "chr1\t10\tA\tG\tB\tNA\tGMKF\tsyn\nchr1\t11\tG\tA\tC\t0.01\tCP\tlof\n");
        assertEquals(0, run("P208",input,"result"));
        var summaries = Files.readAllLines(root.resolve("result/summary.tsv"));
        assertTrue(summaries.contains("all\tall\t4\t3\t3\t1\t1\t1\t1\t1\t1\t1"));
        assertTrue(summaries.contains("cohort\tCP\t2\t2\t2\t0\t1\t1\t0\t1\t1\t1"));
        var rows = Files.readAllLines(root.resolve("result/rows.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(2).endsWith("\t0.001\tfalse"));
        assertTrue(rows.get(3).endsWith("\tNA\tNA"));
        assertTrue(Files.readString(root.resolve("result/WARNINGS.md")).contains("Post-selection"));
    }

    @Test void keepsReportedAndSuspectedDeNovoLabelsSeparate() throws Exception {
        Path input = root.resolve("vws.tsv");
        Files.writeString(input,VWS + "chr3\t5\tA\tG\tPRKCI\t0.005\tde novo\tp.N383S\n" +
                "chr3\t5\tA\tG\tPRKCI\t.\tunknown - suspect de novo\tp.N383S\n");
        assertEquals(0,run("P222",input,"vws"));
        var summaries = Files.readAllLines(root.resolve("vws/summary.tsv"));
        assertTrue(summaries.contains("inheritance\tde novo\t1\t1\t1\t0\t0\t0\t1\t0\t0\t0"));
        assertTrue(summaries.contains("inheritance\tunknown - suspect de novo\t1\t1\t1\t1\t0\t0\t0\t0\t0\t0"));
        assertEquals(2,run("P222",input,"vws"));
    }

    @Test void missingOrInvalidInputsProvideDiagnosticsWithoutScientificProducts() throws Exception {
        assertEquals(3,run("P208",root.resolve("absent.xlsx"),"skipped"));
        for (String value : List.of("Infinity", "NaN", "-0.001", "2", "typo")) {
            Path input = root.resolve("bad-" + value + ".tsv");
            Files.writeString(input,CP + "chr1\t1\tA\tT\tA\t" + value + "\tCP\tmis\n");
            assertEquals(2,run("P208",input,"failed-" + value));
            assertFalse(Files.exists(root.resolve("failed-" + value).resolve("rows.tsv")));
            assertTrue(Files.exists(root.resolve("failed-" + value).resolve("WARNINGS.md")));
        }
    }
}
