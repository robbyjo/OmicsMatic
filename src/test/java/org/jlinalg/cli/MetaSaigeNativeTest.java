/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.jlinalg.settest.MetaSaigeCct;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MetaSaigeNativeTest {
    @TempDir Path dir;
    private final PrintStream quiet = new PrintStream(OutputStream.nullOutputStream());
    private Path file(String name, String contents) throws Exception {
        Path p = dir.resolve(name);
        Files.writeString(p, contents);
        return p;
    }
    private int run(String operation, String name, String... options) {
        var args = new ArrayList<>(List.of(operation, "--out", dir.resolve(name).toString()));
        args.addAll(List.of(options));
        return MetaSaigeNative.run(args.toArray(String[]::new), quiet, quiet);
    }

    @Test void originalRMaskCctAcrossBothTailBranches() {
        // Evaluated by the v1.0 CCT on R 4.6.2 using the publication-tagged source.
        assertEquals(0.18867733629880334, combine(.1,.2,.5), 2e-16);
        assertEquals(3.0000113504513592e-11, combine(1e-11,.1,.2));
        assertEquals(9.9920072216264089e-16, combine(1e-15,1e-15));
        assertEquals(1.6084884500541985e-16, combine(1e-16,1e-16), 1e-31);
        assertEquals(1.8181818181818184e-20, combine(1e-20,1e-19), 1e-35);
        assertEquals(.5, combine(.25,.75));
        assertTrue(MetaSaigeCct.combine(new double[]{Double.MIN_VALUE,.5}).overflow());
    }
    private static double combine(double... p) { return MetaSaigeCct.combine(p).pValue(); }

    @Test void zeroPrecedesOneAndOneUsesBonferroniFallback() {
        assertEquals(0, combine(0,1,.75));
        var result = MetaSaigeCct.combine(new double[]{.99,.001,1});
        assertEquals(.003, result.pValue());
        assertTrue(result.exactOneFallback());
        assertThrows(IllegalArgumentException.class, () -> combine(0,Double.NaN));
        assertThrows(IllegalArgumentException.class, () -> combine());
    }

    @Test void depositedCauchyRemainsIndependentOfInputMaskValues() throws Exception {
        Path p = file("meta_070_all.txt", "CHR\tGENE\tpval\tmask\n1\tA\t.001\tm1\n1\tA\t.7\tcauchy\n"
                + "1\tB\tNA\tm1\n1\tA\t1\tm2\n1\tC\t.5\tcauchy\n2\tA\t0\tm1\n");
        assertEquals(0, run("combine-masks", "groups", "--input", p.toString()));
        String rows = Files.readString(dir.resolve("groups/combined.tsv"));
        assertTrue(rows.contains("070\t1\tA\t2\t0.002\t0.7\texact-one-fallback"));
        assertTrue(rows.contains("070\t1\tB\t1\tNA\tNA\tmissing-mask-p"));
        assertTrue(rows.contains("070\t1\tC\t0\tNA\t0.5\tno-component-rows"));
        assertTrue(rows.contains("070\t2\tA\t1\t0.0\tNA\tcomputed"));
        assertTrue(Files.readString(dir.resolve("groups/WARNINGS.md")).contains("--mask-p-column"));
    }

    @Test void rawMaskColumnLeavesOriginalReportedRowUntouched() throws Exception {
        Path p = file("raw.tsv","CHR\tGENE\tGroup\tPval\traw\n7\tGCK\tlof_0.01\t.9\t0\n"
                + "7\tGCK\tCauchy\t.1\tNA\n");
        assertEquals(0, run("combine-masks","raw", "--input",p.toString(),"--mask-p-column","raw"));
        assertTrue(Files.readString(dir.resolve("raw/combined.tsv")).contains("\t1\t0.0\t0.1\tcomputed"));
    }

    @Test void scanUsesPublishedRowsStrictThresholdsAndLiteralPhenotypeIDs() throws Exception {
        file("one.tsv", "CHR\tGENE\tpval\tmask\n1\tA\t0\tm1\n1\tA\t.25\tcauchy\n1\tB\t.125\tcauchy\n"
                + "1\tC\t.124\tcauchy\n2\tC\tNA\tcauchy\n");
        Path list = file("tables.tsv", "phenotype\tfile\n070\tone.tsv\n");
        assertEquals(0, run("scan-results","scan", "--tables", list.toString(),
                "--exome-threshold",".25","--phenotypes-tested","2"));
        assertEquals(List.of("phenotype\tCHR\tGENE\treported_cauchy\texome_wide\tphenome_wide",
                "070\t1\tB\t0.125\ttrue\tfalse","070\t1\tC\t0.124\ttrue\ttrue"),
                Files.readAllLines(dir.resolve("scan/significant.tsv")));
        assertTrue(Files.readString(dir.resolve("scan/WARNINGS.md")).contains("P is missing: 1"));
    }

    @Test void malformedOrIncompleteTablesCannotPublishPartialResults() throws Exception {
        Path p = file("duplicates.tsv","CHR\tGENE\tpval\tmask\n1\tA\t.1\tm\n1\tA\t.2\tm\n");
        assertEquals(2, run("combine-masks", "dups", "--input",p.toString()));
        assertFalse(Files.exists(dir.resolve("dups/combined.tsv")));
        assertTrue(Files.readString(dir.resolve("dups/WARNINGS.md")).contains("Duplicate mask"));
        assertEquals(3, run("scan-results","missing","--input",dir.resolve("absent").toString()));
        assertThrows(java.io.IOException.class, () -> MetaSaigeTables.probability("1e-999"));
        assertThrows(java.io.IOException.class, () -> MetaSaigeTables.probability("1.00000000000000000001"));
    }

    @Test void invalidPublishedMasksKeepTheirTokensAndNeverEraseIndependentGeneTests() throws Exception {
        Path table = file("mixed.tsv", "CHR\tGENE\tpval\tmask\n1\tABCA4\t1.00010540953589\t0.0001_lof\n"
                + "1\tABCA4\t.00000001\tcauchy\n1\tB\t.4\tlof\n1\tB\t.6\tcauchy\n");
        assertEquals(0, run("scan-results","kept","--input",table.toString()));
        assertTrue(Files.readString(dir.resolve("kept/significant.tsv")).contains("ABCA4\t1.0E-8"));
        assertEquals(0, run("combine-masks","rejected","--input",table.toString()));
        assertTrue(Files.readString(dir.resolve("rejected/invalid-p-values.tsv")).contains("0.0001_lof\t1.00010540953589"));
        assertTrue(Files.readString(dir.resolve("rejected/combined.tsv")).contains("ABCA4\t1\tNA\t1.0E-8\tinvalid-mask-p"));
        assertTrue(Files.readString(dir.resolve("rejected/combined.tsv")).contains("\tB\t1\t"));
    }

    @Test void validScanCanYieldZeroHits() throws Exception {
        Path p = file("zero.tsv","CHR\tGENE\tpval\tmask\n3\tA\t.4\tlof\n3\tA\t.4\tcauchy\n");
        assertEquals(0, run("scan-results","none","--input",p.toString()));
        assertEquals(1, Files.readAllLines(dir.resolve("none/significant.tsv")).size());
        assertEquals(0, run("combine-masks","one","--input",p.toString()));
        assertEquals(2, run("combine-masks","one","--input",p.toString()));
    }
}
