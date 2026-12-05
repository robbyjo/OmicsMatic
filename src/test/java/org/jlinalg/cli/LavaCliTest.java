/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;

import static org.junit.jupiter.api.Assertions.*;

class LavaCliTest {
    @TempDir Path dir;
    private static final String STATUS = "locus\tchr\tstart\tstop\tn.snps\tn.pcs\tstatus\tunivariate_rows\tbivariate_rows\tdetail\n";
    private static final String HEAD = "locus\tchr\tstart\tstop\tn.snps\tn.pcs\t";
    private static final String LOC = "100\t1\t100\t200\t15\t10\t";

    @Test void checkedTablesPreserveUndefinedAndSkippedRows() throws IOException {
        Files.writeString(dir.resolve("loci.tsv"), STATUS + LOC + "completed\t2\t1\t\n"
                + "101\t2\t300\t400\tNA\tNA\tno-testable-locus\t0\t0\tNo overlapping SNPs\n");
        Files.writeString(dir.resolve("univariate.tsv"), HEAD + "phen\th2.obs\tp\n"
                + LOC + "a\t-0.01\t0.9\n" + LOC + "b\t0.02\t0.01\n");
        Files.writeString(dir.resolve("bivariate.tsv"), HEAD + "phen1\tphen2\trho\tp\n" + LOC + "a\tb\tNA\tNA\n");
        var counts = LavaCli.checkTables(dir);
        assertEquals(2L, counts.get("loci_attempted"));
        assertEquals(1L, counts.get("bivariate_rows"));
        assertTrue(Files.readString(dir.resolve("bivariate.tsv")).contains("NA\tNA"));
        Files.writeString(dir.resolve("bivariate.tsv"), HEAD + "phen1\tphen2\trho\tp\n");
        assertThrows(IOException.class, () -> LavaCli.checkTables(dir));
    }

    @Test void headerOnlyPairTableIsValidWhenNoPairPasses() throws IOException {
        Files.writeString(dir.resolve("loci.tsv"), STATUS + LOC + "no-bivariate-pairs\t1\t0\tNo eligible pair\n");
        Files.writeString(dir.resolve("univariate.tsv"), HEAD + "phen\th2.obs\tp\n" + LOC + "trait\t0.003\t0.5\n");
        Files.writeString(dir.resolve("bivariate.tsv"), HEAD + "phen1\tphen2\trho\tp\n");
        assertEquals(0L, LavaCli.checkTables(dir).get("bivariate_rows"));
    }

    @Test void missingRuntimeProducesActionableSkip() throws Exception {
        Path result = dir.resolve("skipped");
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            int rc = JLinAlgCli.run(new String[]{"lava", "--no-config", "--input-info", "info", "--ref-prefix", "ref",
                    "--loci", "loci", "--sample-overlap", "none", "--rscript", dir.resolve("absent").toString(),
                    "--out", result.toString()}, log, log);
            assertEquals(3, rc, bytes::toString);
        }
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("LAVA 0.1.0"));
        assertFalse(Files.exists(result.resolve("results")));
    }
}
