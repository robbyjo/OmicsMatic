/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class VcftoolsFstTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
            + "\tA1\tA2\tA3\tB1\tB2\tB3\tB4\tB5\n";

    private String site(int pos, String alt, String gt) {
        return "1\t" + pos + "\tr" + pos + "\tA\t" + alt + "\t.\tPASS\t.\tGT\t" + gt.replace(' ', '\t') + "\n";
    }

    private Path vcf(String records) throws Exception {
        Path file = root.resolve("control.vcf.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write((HEADER + records).getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private int run(Path input, String group1, String group2, String name) throws Exception {
        Path a = Files.writeString(root.resolve("a.txt"), group1.replace(' ', '\n') + "\n");
        Path b = Files.writeString(root.resolve("b.txt"), group2.replace(' ', '\n') + "\n");
        var stream = new PrintStream(messages);
        return VcftoolsCli.run(new String[]{"fst-sites", "--input", input.toString(), "--pop1", a.toString(),
                "--pop2", b.toString(), "--out", root.resolve(name).toString()}, stream, stream);
    }

    @Test void reproducesStockDiploidAndPartialCallsAndAggregation() throws Exception {
        // VCFtools 0.1.16 ORIGINAL-CONTROLS.json, missing-ploidy-fst, first two diploid sites.
        String partial = "1\t2\tr2\tA\tG\t.\tPASS\t.\tDP:GT:AD\t10:0/.:.\t8:./1:."
                + "\t3:0|0:.\t4:1/1:.\t4:0|.:.\t4:.|0:.\t4:0|1:.\t4:0/1:.\n";
        Path input = vcf(site(1, "G", "0/0 0/1 0/1 1/1 1/1 0/1 0/1 0/0") + partial);
        assertEquals(0, run(input, "A3 A2 A1", "B5 B2 B4 B1 B3", "out"), messages.toString());
        List<String> rows = Files.readAllLines(root.resolve("out/fst.tsv"));
        assertEquals("CHROM\tPOS\tID\tN_POP1\tN_POP2\tWEIR_AND_COCKERHAM_FST", rows.get(0));
        String[] first = rows.get(1).split("\t"), second = rows.get(2).split("\t");
        assertEquals("3", first[3]);
        assertEquals("5", first[4]);
        assertEquals(-0.0111188, Double.parseDouble(first[5]), 5e-8);
        assertEquals("1", second[3]);
        assertEquals("3", second[4]);
        assertEquals(0.444444, Double.parseDouble(second[5]), 5e-7);
        String[] summary = Files.readAllLines(root.resolve("out/summary.tsv")).get(1).split("\t");
        assertEquals("2", summary[1]);
        assertEquals("0", summary[2]);
        assertEquals(0.21666, Double.parseDouble(summary[3]), 5e-6);
        assertEquals(0.2552, Double.parseDouble(summary[4]), 5e-5);
    }

    @Test void retainsInvariantSitesAndCompletelyMissingPopulation() throws Exception {
        Path input = vcf(site(1, "G", "0|0 0|0 0|0 1|1 1|1 1|1 1|1 1|1")
                + site(2, "G", "0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0")
                + site(3, "G", "0/1 0/0 0/1 .|. ./. ./. ./. .|.")
                + site(4, "G", "./. .|. ./. .|. ./. ./. ./. .|."));
        assertEquals(0, run(input, "A1 A2 A3", "B1 B2 B3 B4 B5", "out"));
        List<String> rows = Files.readAllLines(root.resolve("out/fst.tsv"));
        assertEquals("1\t1\tr1\t3\t5\t1.0", rows.get(1));
        assertEquals("1\t2\tr2\t3\t5\tNaN", rows.get(2));
        assertEquals("1\t3\tr3\t3\t0\tNaN", rows.get(3));
        assertEquals("1\t4\tr4\t0\t0\tNaN", rows.get(4));
        assertEquals("4\t1\t3\t1.0\t1.0", Files.readAllLines(root.resolve("out/summary.tsv")).get(1));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("3 of 4"));
        assertEquals(0, run(input, "A1", "B1", "one"));
        assertEquals("4\t0\t4\tNaN\tNaN", Files.readAllLines(root.resolve("one/summary.tsv")).get(1));
    }

    @Test void refusesUnsupportedRecordsAndPublishesNoPartialSiteTable() throws Exception {
        String valid = site(1, "G", "0/0 0/0 0/1 1/1 1/0 0/0 0/1 1/1");
        List<String> bad = List.of(site(2, "T,G", "0/0 0/0 0/1 1/1 1/0 0/0 0/1 1/1"),
                site(2, "G", "0/0 0/0 0/1 1 0/1 0/0 0/1 1/1"),
                site(2, "G", "0/0 0/0 0/1 0/1/0 0/1 0/0 0/1 1/1"),
                site(2, "G", "0/0 0/0 0/1 2/1 0/1 0/0 0/1 1/1"),
                site(2, "G", "0/0 0/0 0/1 . 0/1 0/0 0/1 1/1"));
        for (String record : bad) {
            assertEquals(2, run(vcf(valid + record), "A1 A2 A3", "B1 B2 B3", "bad"));
            assertFalse(Files.exists(root.resolve("bad")));
        }
        assertTrue(messages.toString().contains("1:2"));
    }

    @Test void ignoresHaploidyOutsideTheTwoSelectedPopulations() throws Exception {
        Path input = vcf(site(1, "G", "0/0 0/0 1 1/1 1/1 0/0 0/0 0/0").replaceFirst("^1", "X"));
        assertEquals(0, run(input, "A1 A2", "B1 B2", "selected"), messages.toString());
        assertEquals("X\t1\tr1\t2\t2\t1.0", Files.readAllLines(root.resolve("selected/fst.tsv")).get(1));
        assertEquals("1\t1\t0\t1.0\t1.0", Files.readAllLines(root.resolve("selected/summary.tsv")).get(1));
        assertEquals(2, run(input, "A1 A2 A3", "B1 B2", "selected-haploid"));
        assertFalse(Files.exists(root.resolve("selected-haploid")));
    }

    @Test void validatesPopulationIdentityAndDistinguishesMissingInputs() throws Exception {
        Path file = vcf("");
        assertEquals(2, run(file, "A1 A1", "B1 B2", "duplicate"));
        assertEquals(2, run(file, "A1 A2", "A2 B1", "overlap"));
        assertEquals(2, run(file, "A1 x", "B1", "absent"));
        assertEquals(3, run(root.resolve("missing.vcf"), "A1", "B1", "skip"));
        assertFalse(Files.exists(root.resolve("skip")));
        assertTrue(messages.toString().contains("SKIP3"));
    }
}
