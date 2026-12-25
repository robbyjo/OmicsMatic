/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import org.jlinalg.genetics.PlinkBedDataset;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PlinkMakeBedTest {
    @TempDir Path tmp;
    private int trial;
    private static final String HEADER = """
            ##fileformat=VCFv4.2
            ##contig=<ID=1,length=248956422>
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
            ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
            ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te
            """;
    private static final String FIRST = "1\t10\trs1\tA\tG\t.\tPASS\t.\tGT\t0/0\t0|1\t1/1\t./.\t1|0\n";
    private static final String SECOND = "1\t20\trs2\tT\tC\t.\tPASS\t.\tGT\t1/1\t./.\t1|0\t0/0\t1|1\n";

    private void invoke(Path out, int expected, String... options) {
        var args = new ArrayList<>(List.of("--task", "make-bed", "--vcf", tmp.resolve("input.vcf").toString(),
                "--genome-build", "GRCh38", "--out", out.toString()));
        args.addAll(List.of(options));
        var buf = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buf)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), buf::toString);
        }
        if (expected != 0) assertTrue(buf.toString().contains(expected == 2 ? "FAIL2" : "SKIP3"), buf::toString);
    }

    private Path run(int expected, String rows, String... options) throws IOException {
        if (rows != null) Files.writeString(tmp.resolve("input.vcf"), HEADER + rows);
        Path out = tmp.resolve("out" + ++trial);
        invoke(out, expected, options);
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected == 0) {
            assertTrue(status.contains("\"status\":\"completed\"") ||
                    status.contains("\"status\":\"completed-with-warnings\""), status);
        } else {
            assertTrue(status.contains(expected == 2 ? "\"status\":\"failed\"" : "\"status\":\"skipped\""), status);
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(expected == 2 ? "FAIL2" : "SKIP3"), warnings);
            for (String name : List.of("panel.bed", "panel.bim", "panel.fam")) {
                assertFalse(Files.exists(out.resolve(name)), name);
            }
        }
        return out;
    }

    private static List<String> records(Path out, String file) throws IOException {
        return Files.readAllLines(out.resolve(file)).stream().map(line -> line.strip().replaceAll("\\s+", " ")).toList();
    }

    private static void bed(Path out, int... payload) throws IOException {
        byte[] expected = new byte[3 + payload.length];
        expected[0] = 0x6c;
        expected[1] = 0x1b;
        expected[2] = 1;
        for (int i = 0; i < payload.length; i++) expected[i + 3] = (byte) payload[i];
        assertArrayEquals(expected, Files.readAllBytes(out.resolve("panel.bed")));
    }

    @Test void variantMajorBytesAndAllele1Dosages() throws IOException {
        Path out = run(0, FIRST + SECOND);
        // Low bits first. REF/REF = 11, heterozygote = 10, ALT/ALT = 00, missing = 01.
        // The fifth sample starts a fresh byte with six zero padding bits per variant.
        bed(out, 0x4b, 0x02, 0xe4, 0x00);
        assertEquals(List.of("1 rs1 0 10 G A", "1 rs2 0 20 C T"), records(out, "panel.bim"));
        assertEquals(List.of("0 a 0 0 0 -9", "0 b 0 0 0 -9", "0 c 0 0 0 -9", "0 d 0 0 0 -9", "0 e 0 0 0 -9"),
                records(out, "panel.fam"));
        try (var dataset = PlinkBedDataset.open(out.resolve("panel"), Set.of("rs1", "rs2"))) {
            assertEquals(2, dataset.variantCount());
            assertEquals(5, dataset.samples().size());
            var variants = dataset.selectedVariants();
            assertEquals("rs1", variants.get(0).id());
            assertEquals("rs2", variants.get(1).id());
            assertArrayEquals(new double[]{0, 1, 2, Double.NaN, 1}, dataset.readAllele1Dosages(variants.get(0)));
            assertArrayEquals(new double[]{2, Double.NaN, 1, 0, 2}, dataset.readAllele1Dosages(variants.get(1)));
        }
    }

    @Test void keepRepacksInVcfOrderAndDoubleIdCopiesIid() throws IOException {
        Path keep = Files.writeString(tmp.resolve("keep.txt"), "e\nb\nd\n");
        Path out = run(0, FIRST + SECOND, "--keep", keep.toString(), "--sample-id", "double-id");
        assertEquals(List.of("b b 0 0 0 -9", "d d 0 0 0 -9", "e e 0 0 0 -9"), records(out, "panel.fam"));
        bed(out, 0x26, 0x0d);
    }

    @Test void missingAndAllUseReferenceFirstForGeneratedIds() throws IOException {
        String rows = FIRST + SECOND.replace("rs2", ".");
        run(2, rows);
        Path filled = run(0, rows, "--variant-id", "missing");
        assertEquals(List.of("1 rs1 0 10 G A", "1 1:20:T:C 0 20 C T"), records(filled, "panel.bim"));
        Path replaced = run(0, rows, "--variant-id", "all");
        assertEquals(List.of("1 1:10:A:G 0 10 G A", "1 1:20:T:C 0 20 C T"), records(replaced, "panel.bim"));
        run(2, rows.replace("rs1", "1:20:T:C"), "--variant-id", "missing");
    }

    @Test void halfCallsOnEitherSide() throws IOException {
        String row = "1\t10\trs1\tA\tG\t.\tPASS\t.\tGT\t0/.\t./1\t1/.\t./0\t1/1\n";
        run(2, row);
        bed(run(0, row, "--half-call", "missing"), 0x55, 0x00);
        bed(run(0, row, "--half-call", "reference"), 0xeb, 0x00);
        bed(run(0, row, "--half-call", "haploid"), 0xc3, 0x00);
    }

    @Test void depthAndQualityMaskIndividualCallsAndIncludeBoundaries() throws IOException {
        String row = "1\t10\trs1\tA\tG\t.\tPASS\t.\tGT:DP:GQ\t0/0:10:20\t0/1:30:21\t1/1:9:22\t1/1:31:20\t1/1:20:19\n";
        bed(run(0, row, "--min-dp", "10", "--max-dp", "30", "--min-gq", "20"), 0x5b, 0x01);
    }

    @Test void badSecondRecordNeverLeavesAPartialPanel() throws IOException {
        run(2, FIRST + SECOND.replace("rs2", "rs1"));
        run(2, FIRST + SECOND.replace("\t20\t", "\t9\t"));
        run(2, FIRST + SECOND.replace("1|1", "0/2"));
    }

    @Test void missingInputSkipsAnalysis() throws IOException {
        run(3, null);
    }

    @Test void existingOutputIsUntouched() throws IOException {
        Path out = run(0, FIRST);
        String priorStatus = Files.readString(out.resolve("analysis-status.json"));
        Files.writeString(tmp.resolve("input.vcf"), HEADER + SECOND);
        invoke(out, 2);
        assertEquals(priorStatus, Files.readString(out.resolve("analysis-status.json")));
        assertEquals(List.of("1 rs1 0 10 G A"), records(out, "panel.bim"));
        bed(out, 0x4b, 0x02);
    }
}
