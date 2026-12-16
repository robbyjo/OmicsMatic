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

class LdlinkrHapTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String markers, String records, String group, String build) throws Exception {
        Files.writeString(root.resolve("variants"), markers);
        Files.writeString(root.resolve("reference.vcf"), "##fileformat=VCFv4.2\n##reference=GRCh37\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tx\ty\tz\n" + records);
        Files.writeString(root.resolve("panel"), "sample\tpop\tsuper_pop\nx\tCEU\tEUR\ny\tYRI\tAFR\nz\tCHB\tEAS\n");
        var stream = new PrintStream(messages);
        return LdlinkrHap.run(new String[]{"--snps", root.resolve("variants").toString(),
                "--input", root.resolve("reference.vcf").toString(), "--panel", root.resolve("panel").toString(),
                "--population",group,"--build",build,"--out",root.resolve("out").toString()},stream,stream);
    }

    @Test void sortsSitesByPositionAndTiedHaplotypesByAlleles() throws Exception {
        String records = "1\t10\trs10\tA\tG\t.\tPASS\t.\tGT\t0|1\t1|0\t0/1\n"
                + "1\t20\trs20\tC\tT\t.\tPASS\t.\tGT\t1|0\t1|0\t0/1\n";
        assertEquals(0, run("rs20\nrs10\n", records, "CEU+YRI", "grch37"));
        assertEquals(List.of("rs10\trs20\tCount\tFrequency", "A\tC\t1\t0.2500", "A\tT\t1\t0.2500",
                "G\tC\t1\t0.2500", "G\tT\t1\t0.2500"), Files.readAllLines(root.resolve("out/haplotypes.tsv")));
    }

    @Test void handlesHaploidyMissingCallsAndReferenceIndelNotation() throws Exception {
        String records = "X\t30\trs30\tAC\tA\t.\tPASS\t.\tGT:DP\t0:8\t1|0:9\t0|.:6\n"
                + "X\t40\trs40\tA\tAT\t.\tPASS\t.\tGT\t1\t0|1\t1|1\n";
        assertEquals(0, run("rs30\nchrX:40\nrs404\n", records, "ALL", "grch37"));
        assertEquals(List.of("rs30\tchrX:40\tCount\tFrequency", "C\tT\t2\t0.6667", "-\t-\t1\t0.3333"),
                Files.readAllLines(root.resolve("out/haplotypes.tsv")));
        String warnings = Files.readString(root.resolve("out/WARNINGS.md"));
        assertTrue(warnings.contains("rs404"));
        assertTrue(warnings.contains("partial"));
    }

    @Test void rejectsMismatchedBuildWithoutPartialProduct() throws Exception {
        String records = "1\t5\trs5\tA\tG\t.\tPASS\t.\tGT\t0|0\t1|1\t0|1\n";
        assertEquals(2, run("rs5\n", records, "EUR", "grch38"));
        assertFalse(Files.exists(root.resolve("out/haplotypes.tsv")));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("conflicts"));
    }

    @Test void rejectsDuplicateCoordinateAndRsIdForOneRecord() throws Exception {
        String records = "1\t5\trs5\tA\tG\t.\tPASS\t.\tGT\t0|0\t1|1\t0|1\n";
        assertEquals(2, run("rs5\nchr1:5\n", records, "EUR", "grch37"));
        assertFalse(Files.exists(root.resolve("out/haplotypes.tsv")));
    }

    @Test void rejectsSecretCommandLineOptionBeforeOpeningLog() {
        Path log = root.resolve("client.log");
        var stream = new PrintStream(messages);
        String fixture = "test-only-secret";
        assertEquals(2, CliRunLogging.run(new String[]{"ldlinkr", "hap-original", "--token="+fixture,
                "--log", log.toString()}, stream, a -> fail("Secret option reached command dispatch")));
        assertFalse(Files.exists(log));
        assertFalse(messages.toString().contains(fixture));
    }
}
