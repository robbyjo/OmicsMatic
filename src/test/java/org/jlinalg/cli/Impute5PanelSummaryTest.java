/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Impute5PanelSummaryTest {
    @TempDir Path dir;
    private static final String HEADER = "Panel\tPhenotype\tCHROM\tGENPOS\tALLELE0\tALLELE1\tA1FREQ\tINFO\n";

    private int run(Path file, String output, String cutoff) {
        return Impute5PanelSummary.run(new String[]{"--input",file.toString(),"--out",dir.resolve(output).toString(),
                "--info-cutoff",cutoff},System.out,System.err);
    }

    @Test void retainsOrderedAllelesAndRepeatedAssociationRows() throws IOException {
        Path input = dir.resolve("measured.tsv.gz");
        String rows = "GEL\tBMI\t1\t5\tA\tG\t0.7\t0.80000000000000001\n"
                + "GEL\tBMI\t1\t5\tA\tG\t0.7\t0.8\n"
                + "GEL\tDBP\t1\t5\tG\tA\t0.3\t0.1\n"
                + "HRC\tBMI\tchr1\t5\tA\tG\tNA\t.\n";
        try (var zipped = new GZIPOutputStream(Files.newOutputStream(input))) {
            zipped.write((HEADER + rows).getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0, run(input,"pass","0.8"));
        List<String> groups = Files.readAllLines(dir.resolve("pass/summary.tsv"));
        assertTrue(groups.contains("ALL\t\t\t4\t3\t1\t1\t1\t1\t0.8\t3\t0.7"));
        assertTrue(groups.contains("PANEL_TRAIT\tGEL\tBMI\t2\t1\t0\t1\t1\t0\t0.800000000000000005\t2\t0.7"));
        assertTrue(groups.contains("PANEL\tHRC\t\t1\t1\t0\t0\t0\t1\tNA\t0\tNA"));
        var sites = Files.readAllLines(dir.resolve("pass/sites.tsv"));
        assertEquals("1\tGEL\tBMI\t1\t5\tA\tG\t0.7\t0.80000000000000001\tABOVE", sites.get(1));
        assertTrue(sites.get(4).endsWith("\tNA\t.\tMISSING"));
    }

    @Test void headerMayBeReorderedAndExtraColumnsIgnored() throws IOException {
        Path input = dir.resolve("other.tsv");
        Files.writeString(input, "INFO\tGENPOS\tCHROM\tALLELE0\tALLELE1\tPanel\tPhenotype\tA1FREQ\tcomment\n"
                + "0\t101\tX\tA\tAT\tone\tboth\t1\tpublished\n");
        assertEquals(0,run(input,"pass","0"));
        assertTrue(Files.readAllLines(dir.resolve("pass/sites.tsv")).get(1).endsWith("\tA\tAT\t1\t0\tEQUAL"));
    }

    @Test void malformedLateRecordCannotPublishPartialProducts() throws IOException {
        Path input = dir.resolve("bad.tsv");
        String valid = "a\tb\t1\t1\tA\tG\t0.2\t0.9\n";
        for (var token : List.of("NaN","1.1","-0.1")) {
            Files.writeString(input,HEADER + valid + "a\tb\t1\t3\tA\tG\t0.2\t" + token + "\n");
            assertEquals(2,run(input,"fail" + token,"0.8"));
            assertFalse(Files.exists(dir.resolve("fail"+token+"/sites.tsv")));
        }
    }

    @Test void handlesHeaderOnlyAndRejectsAmbiguousKeys() throws IOException {
        Path input = dir.resolve("empty.tsv");
        Files.writeString(input,HEADER);
        assertEquals(0,run(input,"empty","1"));
        assertTrue(Files.readString(dir.resolve("empty/summary.tsv")).contains("ALL\t\t\t0\t0\t0\t0\t0\t0\tNA\t0\tNA"));
        Files.writeString(input,HEADER + "a\tb\t1\t01\tG\tT\t.1\t.3\n");
        assertEquals(2,run(input,"badpos","1"));
        Files.writeString(input,HEADER.replace("ALLELE0","ALLELE1"));
        assertEquals(2,run(input,"duph","1"));
        assertEquals(2,run(input,"badcut","NA"));
    }
}
