/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PlinkHardCallsTest {
    @TempDir Path tmp;
    private int trial;
    private static final String HEADER = """
            ##fileformat=VCFv4.2
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
            ##FORMAT=<ID=DS,Number=1,Type=Float,Description="ALT dosage">
            ##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta_1\tb\tc\td\te
            """;
    private static final String SITE = "1\t10\trs1\tA\tG\t.\tPASS\t.\t";
    private static final String DS = "DS\t0\t1\t2\t.\t0.5\n";
    private static final String OXFORD = """
            ID_1 ID_2 missing
            0 0 0
            F_a a_1 0
            G b 0
            H c 0
            I d 0
            J e 0
            """;

    private Path run(int code, String build, String... options) throws IOException {
        Path out = tmp.resolve("out" + ++trial);
        var args = new ArrayList<>(List.of("--task", "make-bed", "--genome-build", build, "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> args + "\n" + log);
        }
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"exit_code\":" + code), status);
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        if (code == 0) {
            assertTrue(status.contains("\"status\":\"completed-with-warnings\""), status);
            assertFalse(warnings.isBlank());
            for (String name : List.of("panel.bed", "panel.bim", "panel.fam", "variants.txt",
                    "qc-samples.tsv", "pca-samples.tsv", "sites.tsv.gz"))
                assertTrue(Files.size(out.resolve(name)) > 0, name);
        } else {
            String marker = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(log.toString().contains(marker), log::toString);
            assertTrue(warnings.contains(marker), warnings);
            assertTrue(status.contains(code == 2 ? "\"status\":\"failed\"" : "\"status\":\"skipped\""), status);
            for (String name : List.of("panel.bed", "panel.bim", "panel.fam", "variants.txt", "sites.tsv.gz"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private Path vcf(int code, String field, String rows, String... extra) throws IOException {
        Path path = Files.writeString(tmp.resolve("input.vcf"), HEADER + rows);
        var options = new ArrayList<>(List.of("--vcf", path.toString(), "--dosage", field));
        options.addAll(List.of(extra));
        return run(code, "GRCh38", options.toArray(String[]::new));
    }

    private static List<String> records(Path out, String file) throws IOException {
        return Files.readAllLines(out.resolve(file)).stream().map(s -> s.strip().replaceAll("\\s+", " ")).toList();
    }

    private static void bed(Path out, int... bytes) throws IOException {
        byte[] expected = new byte[bytes.length + 3];
        expected[0] = 0x6c;
        expected[1] = 0x1b;
        expected[2] = 1;
        for (int i = 0; i < bytes.length; i++) expected[i + 3] = (byte) bytes[i];
        assertArrayEquals(expected, Files.readAllBytes(out.resolve("panel.bed")));
    }

    private static String units(int... doses) {
        var row = new StringBuilder("DS");
        for (int dose : doses) row.append('\t').append(dose / 16384.0);
        return row.append('\n').toString();
    }

    @Test void defaultDistanceIncludes1638UnitsOnEachSideAndRejects1639() throws IOException {
        String rows = SITE + units(1638, 1639, 16384 - 1638, 16384 - 1639, 8192)
                + "1\t20\trs2\tT\tC\t.\tPASS\t.\t" + units(16384 + 1638, 16384 + 1639, 32768 - 1638, 32768 - 1639, 24576)
                + "1\t30\trs3\tG\tT\t.\tPASS\t.\tDS\t0.1\t0.9\t1.1\t1.9\t.\n";
        // BED codes in sample order are 3,1,2,1,1 then 2,1,0,1,1 then 3,2,2,0,1.
        Path out = vcf(0, "DS", rows);
        bed(out, 0x67, 1, 0x46, 1, 0x2b, 1);
        bed(vcf(0, "DS", rows, "--hard-call-threshold", "0.1"), 0x67, 1, 0x46, 1, 0x2b, 1);
        assertEquals(List.of("1 rs1 0 10 G A", "1 rs2 0 20 C T", "1 rs3 0 30 T G"), records(out, "panel.bim"));
        try (var in = new GZIPInputStream(Files.newInputStream(out.resolve("sites.tsv.gz")))) {
            String audit = new String(in.readAllBytes(), StandardCharsets.UTF_8);
            assertTrue(audit.contains("\trs1\t3\t1\tretained\t"), audit);
            assertTrue(audit.contains("\trs2\t3\t3\tretained\t"), audit);
            assertTrue(audit.contains("\trs3\t1\t4\tretained\t"), audit);
        }
    }

    @Test void thresholdsZeroAndQuarterApplyToQuantizedCalls() throws IOException {
        String rows = SITE + units(0, 16384, 16383, 28672, 8192);
        bed(vcf(0, "DS", rows, "--hard-call-threshold", "0"), 0x5b, 1);
        bed(vcf(0, "DS", rows, "--hard-call-threshold", "0.25"), 0x2b, 1);
    }

    @Test void missingDoseFallsBackToGtButUncertainDoseOverridesGt() throws IOException {
        String rows = SITE + "GT:DS\t0/0:2\t1/1:0.5\t1|0:.\t0/0\t./.:.\n";
        Path out = vcf(0, "DS", rows);
        bed(out, 0xe4, 1);
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("Used GT for 2"), warnings);
        assertTrue(warnings.contains("missing"), warnings);
    }

    @Test void selectedGpOverridesDsAndUsesNormalizedExpectation() throws IOException {
        // A bimodal GP gives dosage 1. Zero mass is missing even with GT, while dots allow GT fallback.
        String rows = SITE + "GT:DS:GP\t0/0:0:0,0,0.8\t1/1:2:0.5,0,0.5\t0/0:0:0,0,0\t0|0:2:.,.,.\t./.:1:.\n";
        bed(vcf(0, "GP", rows), 0xd8, 1);
        bed(vcf(0, "DS", rows), 0x33, 2);
    }

    @Test void keepReordersNeitherSamplesNorPackedCalls() throws IOException {
        Path keep = Files.writeString(tmp.resolve("keep.txt"), "e\nc\na_1\n");
        Path out = vcf(0, "DS", SITE + DS, "--keep", keep.toString(), "--sample-id", "double-id");
        bed(out, 0x13);
        assertEquals(List.of("a_1 a_1 0 0 0 -9", "c c 0 0 0 -9", "e e 0 0 0 -9"), records(out, "panel.fam"));
        Files.writeString(keep, "b\nc\nunknown\n");
        vcf(2, "DS", SITE + DS, "--keep", keep.toString());
    }

    @Test void repeatedPositionsCanBeKeptOrEntirelyExcluded() throws IOException {
        String rows = SITE + DS + SITE.replace("rs1", "rs2") + DS
                + "1\t11\trs3\tC\tG\t.\tPASS\t.\tDS\t2\t2\t1\t0\t1\n";
        Path kept = vcf(0, "DS", rows, "--duplicate-positions", "keep");
        assertEquals(List.of("rs1", "rs2", "rs3"), records(kept, "variants.txt"));
        Path filtered = vcf(0, "DS", rows, "--duplicate-positions", "exclude-all");
        assertEquals(List.of("rs3"), records(filtered, "variants.txt"));
        bed(filtered, 0xe0, 2);
        assertTrue(Files.readString(filtered.resolve("WARNINGS.md")).contains("removed rows 2"));
    }

    private Path bgen() throws Exception {
        Path input = tmp.resolve("input.bgen");
        var marker = new BgenLayout2.Variant("internal", "rs4", "2", 40, "G", "C");
        BgenLayout2.write(input, List.of("a_1", "b", "c", "d", "e"), List.of(marker),
                "", 16, "zlib", true, (i, block) -> {
                    block.add(1, 0, 0);
                    block.add(0, 1, 0);
                    block.add(0, 0, 1);
                    block.add(0.5, 0.5, 0);
                    block.add(Double.NaN, Double.NaN, Double.NaN);
                });
        return input;
    }

    @Test void bgenRefModeReversesHomozygotesAndBimAllelesTogether() throws Exception {
        String file = bgen().toString();
        Path first = run(0, "GRCh37", "--bgen", file, "--ref-mode", "ref-first");
        assertEquals(List.of("2 rs4 0 40 C G"), records(first, "panel.bim"));
        assertEquals("0 a_1 0 0 0 -9", records(first, "panel.fam").get(0));
        bed(first, 0x4b, 1);
        Path sample = Files.writeString(tmp.resolve("input.sample"), OXFORD);
        Path last = run(0, "GRCh37", "--bgen", file, "--ref-mode", "ref-last", "--sample", sample.toString());
        assertEquals(List.of("2 rs4 0 40 G C"), records(last, "panel.bim"));
        assertEquals(List.of("F_a a_1 0 0 0 -9", "G b 0 0 0 -9", "H c 0 0 0 -9",
                "I d 0 0 0 -9", "J e 0 0 0 -9"), records(last, "panel.fam"));
        bed(last, 0x78, 1);
        Files.writeString(sample, OXFORD.replace("G b 0\nH c 0", "H c 0\nG b 0"));
        run(2, "GRCh37", "--bgen", file, "--ref-mode", "ref-last", "--sample", sample.toString());
    }

    @Test void invalidInputCombinationsFailBeforePublishing() throws Exception {
        String file = bgen().toString();
        run(2, "GRCh37", "--bgen", file);
        run(2, "GRCh37", "--bgen", file, "--ref-mode", "guess");
        run(2, "GRCh37", "--bgen", file, "--ref-mode", "ref-first", "--dosage", "DS");
        vcf(2, "DS", SITE + DS, "--bgen", file, "--ref-mode", "ref-first");
        vcf(2, "DS", SITE + DS, "--ref-mode", "ref-last");
        vcf(2, "GT", SITE + DS);
        for (String bad : List.of("-0.01", "0.5", "1", "NaN", "Infinity"))
            vcf(2, "DS", SITE + DS, "--hard-call-threshold", bad);
        for (String option : List.of("--duplicate-ids exclude-all", "--sites snps", "--half-call missing",
                "--variant-id all", "--pass-only true", "--min-dp 1", "--max-dp 100", "--min-gq 1"))
            vcf(2, "DS", SITE + DS, option.split(" "));
    }

    @Test void invalidSecondRecordFailsWithoutAPartialPanel() throws IOException {
        String second = "1\t20\trs2\tT\tC\t.\tPASS\t.\t";
        for (String bad : List.of("NaN", "2.1", "-0.1"))
            vcf(2, "DS", SITE + DS + second + DS.replace("0.5", bad));
        String gp = "GP\t1,0,0\t0,1,0\t0,0,1\t.\t0,1,0\n";
        for (String bad : List.of("0,1", "0,0,1.1", "0,-1,1", "0,NaN,1"))
            vcf(2, "GP", SITE + gp + second + gp.replace("0,0,1", bad));
        vcf(2, "DS", SITE + DS + second.replace("rs2", "rs1") + DS);
        vcf(2, "DS", SITE + DS + second.replace("\t20\t", "\t9\t") + DS);
        vcf(2, "DS", SITE + DS + second + "GT:DS\t0/.:.\t0/0:1\t0/1:0\t1/1:2\t./.:.\n");
    }

    @Test void vcfMetadataAndGtOnlyOptionsAreChecked() throws IOException {
        Path file = tmp.resolve("headers.vcf");
        for (String header : List.of("##reference=GRCh37", "##contig=<ID=1,length=9>")) {
            Files.writeString(file, HEADER.replace("##FORMAT=<ID=GT", header + "\n##FORMAT=<ID=GT") + SITE + DS);
            run(2, "GRCh38", "--vcf", file.toString(), "--dosage", "DS");
        }
        Files.writeString(file, HEADER + SITE + "GT\t0/0\t0/1\t1/1\t./.\t0/0\n");
        run(2, "GRCh38", "--vcf", file.toString(), "--hard-call-threshold", "0.1");
        run(2, "GRCh38", "--vcf", file.toString(), "--sample", file.toString());
    }

    @Test void absentInputsAreSkipped() throws IOException {
        run(3, "GRCh38", "--vcf", tmp.resolve("missing.vcf").toString(), "--dosage", "DS");
        run(3, "GRCh37", "--bgen", tmp.resolve("missing.bgen").toString(), "--ref-mode", "ref-first");
    }
}
