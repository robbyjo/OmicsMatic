/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GvcfSexCheckTest {
    private static final String PANEL = "CHROM\tPOS\tREF\tALT\tAF_NFE\n";
    private static final String VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tcase1\n";
    @TempDir Path dir;

    private static String site(int pos, String af) {
        return "X\t" + pos + "\tA\tG\t" + af + "\n";
    }

    private static String row(int pos, String ref, String alt, String filter, String sample) {
        return "chrX\t" + pos + "\t.\t" + ref + "\t" + alt + "\t.\t" + filter + "\t.\tGT:DP:FT\t" + sample + "\n";
    }

    private static String call(int pos, String gt) {
        return row(pos, "A", "G", "PASS", gt);
    }

    private GvcfSexCheck.Result check(String sites, String calls, int minSites, String minRate) throws IOException {
        return GvcfSexCheck.analyze(Files.writeString(dir.resolve("sites"), PANEL + sites),
                Files.writeString(dir.resolve("calls"), VCF + calls), minSites, new BigDecimal(minRate));
    }

    @Test void strictMafOnBothSidesAndCompressedStreams() throws IOException {
        String sites = site(1, "0") + site(2, ".2") + site(3, "0.20000000000000001")
                + site(4, "0.79999999999999999") + site(5, "8e-1") + site(6, "1");
        Path panel = dir.resolve("panel"), vcf = dir.resolve("vcf");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(panel))) {
            gzip.write((PANEL + sites).replace("\n", "\r\n").getBytes(StandardCharsets.UTF_8));
        }
        try (var bgzf = new BlockCompressedOutputStream(vcf.toFile())) {
            bgzf.write((VCF + call(4, "1|0")).getBytes(StandardCharsets.UTF_8));
            bgzf.flush();
            bgzf.write(call(3, "1/1").stripTrailing().getBytes(StandardCharsets.UTF_8));
        }
        var r = GvcfSexCheck.analyze(panel, vcf, 2, BigDecimal.ONE);
        assertEquals("case1", r.sample());
        assertEquals(6, r.panelSites());
        assertEquals(2, r.eligible());
        assertEquals(2, r.called());
        assertEquals(1, r.heterozygous());
        assertEquals(0, new BigDecimal("0.6400000000000000239999999999999996").compareTo(r.expected()));
        assertEquals("FEMALE", r.classification());
        assertEquals("1", r.callRate());
    }

    @Test void excludesEachUnusableLocusOnceAndUsesOnlyPassingDiploidsForExpectation() throws IOException {
        StringBuilder panel = new StringBuilder();
        for (int i = 1; i <= 15; i++) panel.append(site(i, i == 1 ? ".25" : ".5"));
        String rows = call(1, "0/1:1:PASS") + row(2, "A", ".", ".", "0|0")
                + row(3, "A", ".", "PASS", "0/0") + call(4, "1/1:2:.")
                + row(5, "A", "G", "low", "./.") + call(6, "0/1:10:LowGQ")
                + call(7, "./1") + row(8, "A", ".", "PASS", ".") + call(9, "0|.")
                + call(10, "1") + row(11, "C", "G", "low", "0/1")
                + row(12, "A", "G,T", "PASS", "0/2") + row(13, "A", "*", ".", "0/1")
                + row(14, "A", "AT", ".", "0/1") + call(15, "0/1").replace("chrX", "1");
        var r = check(panel.toString(), rows, 4, "0.25");
        assertEquals(15, r.eligible());
        assertEquals(4, r.called());
        assertEquals(1, r.heterozygous());
        assertEquals(1, r.absent());
        assertEquals(2, r.filtered());
        assertEquals(3, r.missing());
        assertEquals(1, r.haploid());
        assertEquals(4, r.mismatched());
        assertEquals(0, new BigDecimal("1.875").compareTo(r.expected()));
        assertEquals("0.5333333333333333333333333333333333", r.ratio());
        assertEquals("0.2666666666666666666666666666666667", r.callRate());
        assertEquals("UNDETERMINED", r.classification());
        assertEquals("OK", r.reason());
    }

    private GvcfSexCheck.Result boundary(int het, String lastAf) throws IOException {
        // 17 SNPs at p=.5 and four at p=.25 give an expected count of exactly ten.
        var sites = new StringBuilder();
        var calls = new StringBuilder();
        for (int i = 1; i <= 21; i++) {
            sites.append(site(i, i <= 17 ? ".5" : i < 21 ? ".25" : lastAf));
            calls.append(call(i, i <= het ? "1|0" : "0/0"));
        }
        return check(sites.toString(), calls.toString(), 21, "1");
    }

    @Test void exactClassificationBeforeRounding() throws IOException {
        for (int het : List.of(3, 7)) {
            var r = boundary(het, ".25");
            assertEquals("0." + het, r.ratio());
            assertEquals("UNDETERMINED", r.classification());
        }
        var below = boundary(3, ".25000000000000000000000000000000000001");
        var above = boundary(7, ".24999999999999999999999999999999999999");
        assertEquals("0.3", below.ratio());
        assertEquals("MALE", below.classification());
        assertEquals("0.7", above.ratio());
        assertEquals("FEMALE", above.classification());
    }

    @Test void noResultPriorityIncludesEmptyPanelsAbsentCallsAndRateEquality() throws IOException {
        for (String sites : List.of("", site(1, "0.8"))) {
            var r = check(sites, "", 1, "1");
            assertEquals("NO_RESULT", r.classification());
            assertTrue(r.reason().startsWith("No eligible"));
            assertEquals("NA", r.ratio());
            assertEquals("NA", r.callRate());
        }
        String panel = site(1, ".5") + site(2, ".5");
        var absent = check(panel, "", 3, "1");
        assertEquals("NO_RESULT", absent.classification());
        assertTrue(absent.reason().startsWith("No usable"));
        assertEquals(2, absent.absent());
        assertEquals("0", absent.callRate());
        assertEquals("NA", absent.ratio());
        var few = check(panel, call(1, "0/1"), 2, "1");
        assertEquals("NO_RESULT", few.classification());
        assertTrue(few.reason().startsWith("Too few"));
        assertEquals("2", few.ratio());
        var low = check(panel, call(1, "0/1"), 1, "0.5000000000000000000000000000000000000001");
        assertEquals("NO_RESULT", low.classification());
        assertTrue(low.reason().startsWith("Call rate"));
        assertEquals("0.5", low.callRate());
        assertEquals("MALE", check(panel, call(1, "0/0"), 1, ".5").classification());
    }

    @Test void rejectsBadOptionsPanelAndHeader() throws IOException {
        for (String bad : List.of(site(0, ".3"), site(-2, ".3"), site(1, "1.01"), site(1, "-.1"),
                site(1, "NaN"), site(1, "."), site(1, ".8") + site(1, ".1").replace("X", "chrX"),
                "1\t1\tA\tG\t.3", "X\t1\tA\tA\t.3", "X\t1\tA\tg\t.3", "X\t1\tA\tGG\t.3")) {
            assertThrows(IOException.class, () -> check(bad, "", 1, "0"), bad);
        }
        assertThrows(IOException.class, () -> check("", "", 0, "0"));
        assertThrows(IOException.class, () -> check("", "", 1, "-0.1"));
        assertThrows(IOException.class, () -> check("", "", 1, "1.01"));
        Path panel = Files.writeString(dir.resolve("panel"), PANEL + site(1, ".5"));
        for (String header : List.of(VCF.replace("case1", "case1\tcase2"), VCF.replace("case1", ""),
                VCF.replace("#CHROM", "CHROM"), VCF.replace("POS", "position"), "")) {
            Path vcf = Files.writeString(dir.resolve("calls"), header);
            assertThrows(IOException.class, () -> GvcfSexCheck.analyze(panel, vcf, 1, BigDecimal.ZERO));
        }
        Path badPanel = Files.writeString(dir.resolve("bad"), PANEL.replace("AF_NFE", "AF"));
        Path vcf = Files.writeString(dir.resolve("good"), VCF);
        assertThrows(IOException.class, () -> GvcfSexCheck.analyze(badPanel, vcf, 1, BigDecimal.ZERO));
    }

    @Test void rejectsGvcfRowsAndInvalidOrAmbiguousGenotypes() {
        String valid = call(1, "0/1");
        for (String bad : List.of(valid + valid.replace("chrX", "X"),
                row(2, "A", "G,<NON_REF>", ".", "0/1"), row(2, "A", "<*>", ".", "0/0"),
                row(1, "A", ".", "PASS", "0/1"), row(1, "A", "A", ".", "0/0"),
                row(1, "A", "G,G", ".", "0/1"), row(1, "A", "Q", ".", "0/1"),
                valid.replace("GT:DP", "DP:GT"), valid.replace("GT:DP", "GT:GT"), valid.stripTrailing() + "\texcess",
                call(1, "0/1/1"), call(1, "0/2"), call(1, "0/"), call(1, "a/1"), call(1, "0/1:2:PASS:x"))) {
            assertThrows(IOException.class, () -> check(site(1, ".5"), bad, 1, "1"), bad);
        }
    }
}
