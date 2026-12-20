/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.P042Vcf.Call;
import org.jlinalg.cli.P042Vcf.Key;
import org.jlinalg.cli.P042Vcf.Kind;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.jlinalg.cli.P042Vcf.Kind.*;
import static org.junit.jupiter.api.Assertions.*;

class P042VcfTest {
    private static final Path CONTROLS = Path.of("src/test/resources/org/jlinalg/sequence");
    private static final String VERSION = "##fileformat=VCFv4.2\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String HEADER = VERSION + COLUMNS + "NORMAL\tTUMOR\n";
    private static final String ROW = "1\t3\t.\tC\tA\t.\tPASS\t.\tAD:AF\t11,0:0\t10,4:0.25\n";

    @TempDir Path tmp;

    private Path write(String text) throws IOException {
        return Files.writeString(tmp.resolve("calls.vcf"), text);
    }

    private List<Call> calls(Path input, Kind kind) throws IOException {
        List<Call> result = new ArrayList<>();
        long emitted = P042Vcf.read(input, kind, "TUMOR", "NORMAL", result::add);
        assertEquals(result.size(), emitted);
        return result;
    }

    private void invalid(String text, Kind kind) throws IOException {
        Path file = write(text);
        assertThrows(IOException.class, () -> calls(file, kind), text);
    }

    @Test void mutectSplitsEveryAlleleAndPreservesExactTumorFractions() throws IOException {
        String header = VERSION + "##tumor_sample=TUMOR\n##normal_sample=NORMAL\n"
                + COLUMNS + "TUMOR\tNORMAL\n";
        String row = "chr1\t77\t.\tAC\tGT,A,ACN\t.\tweak_evidence;strand_bias\tAF=0,0,0\tAF:AD"
                + "\t0.123456789012345678901,0,2.5e-2:54,8,1,3\t0,0,0:81,0,2,1\n";
        List<Call> result = calls(write(header + row), MUTECT2);
        assertEquals(List.of(new Key("chr1", 77, "AC", "GT"), new Key("chr1", 77, "AC", "A"),
                new Key("chr1", 77, "AC", "ACN")), result.stream().map(Call::key).toList());
        assertEquals(List.of(8L, 1L, 3L), result.stream().map(Call::tumorAlt).toList());
        assertEquals(List.of(0L, 2L, 1L), result.stream().map(Call::normalAlt).toList());
        for (Call c : result) assertEquals("weak_evidence;strand_bias", c.filter());
        assertEquals(0, new BigDecimal("0.123456789012345678901").compareTo(result.get(0).af()));
        assertEquals(0, BigDecimal.ZERO.compareTo(result.get(1).af()));
        assertEquals(0, new BigDecimal("0.025").compareTo(result.get(2).af()));
    }

    @Test void missingValuesStayMissingIncludingWhenInfoAfOrDepthIsAvailable() throws IOException {
        List<Call> result = calls(write(HEADER
                + "1\t10\t.\tG\tA,C\t.\t.\tAF=0.1,0.2\tAD:AF\t80,.,5:.\t9,2,.:.,1\n"
                + "1\t11\t.\tG\tA\t.\tPASS\tAF=0.45\tAD\t.\t11,9\n"
                + "1\t12\t.\tN\tA\t.\tPASS\t.\tGT\t0/0\t0/1\n"), MUTECT2);
        assertEquals(4, result.size());
        assertEquals(new Call(new Key("1", 10, "G", "A"), ".", 2L, null, null), result.get(0));
        assertNull(result.get(1).tumorAlt());
        assertEquals(5L, result.get(1).normalAlt());
        assertEquals(0, BigDecimal.ONE.compareTo(result.get(1).af()));
        assertEquals(new Call(new Key("1", 11, "G", "A"), "PASS", 9L, null, null), result.get(2));
        assertEquals(new Call(new Key("1", 12, "N", "A"), "PASS", null, null, null), result.get(3));
    }

    @Test void recognizesGzipByMagicAndAcceptsPlainTextRegardlessOfSuffix() throws IOException {
        Path gzip = tmp.resolve("compressed.bin");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(gzip))) {
            stream.write((HEADER + ROW).getBytes(StandardCharsets.UTF_8));
        }
        Path plain = Files.writeString(tmp.resolve("plain.gz"), HEADER + ROW);
        assertEquals(1, calls(gzip, MUTECT2).size());
        assertEquals(calls(plain, MUTECT2), calls(gzip, MUTECT2));
    }

    @Test void rejectsMalformedUtf8EvenInAnIgnoredComment() throws IOException {
        byte[] bytes = (VERSION + "##source=bad\n" + COLUMNS + "NORMAL\tTUMOR\n" + ROW)
                .getBytes(StandardCharsets.UTF_8);
        bytes[VERSION.length() + "##source=".length()] = (byte) 0xff;
        Path file = Files.write(tmp.resolve("invalid.vcf"), bytes);
        assertThrows(IOException.class, () -> calls(file, MUTECT2));
    }

    @Test void enforcesColumnNamesPairedSamplesAndRoleMetadata() throws IOException {
        for (String samples : List.of("NORMAL", "NORMAL\tTUMOR\tTHIRD", "NORMAL\tNORMAL",
                "TUMOR\tTUMOR", "NORMAL\tOTHER", "OTHER\tTUMOR")) {
            invalid(VERSION + COLUMNS + samples + "\n", MUTECT2);
        }
        invalid(HEADER.replace("FORMAT", "FIELDS") + ROW, MUTECT2);
        invalid(HEADER.replace("REF\tALT", "ALT\tREF") + ROW, MUTECT2);
        invalid(VERSION + ROW, MUTECT2);
        invalid(VERSION + "##tumor_sample=NORMAL\n" + COLUMNS + "NORMAL\tTUMOR\n" + ROW, MUTECT2);
        invalid(VERSION + "##normal_sample=OTHER\n" + COLUMNS + "NORMAL\tTUMOR\n" + ROW, MUTECT2);
        assertTrue(calls(write(HEADER), MUTECT2).isEmpty());
    }

    @Test void controlsIncludeRealPairedStrelkaOutputsAndExcludeUnpairedMutect() throws IOException {
        Path paired = CONTROLS.resolve("strelka2-original-control");
        List<Call> snvs = calls(paired.resolve("somatic.snvs.vcf"), SNV);
        assertEquals(17, snvs.size());
        assertEquals(new Key("demo20", 991, "C", "G"), snvs.get(0).key());
        assertEquals(List.of(5L, 10L, 12L, 19L, 12L, 9L, 0L, 11L, 14L, 18L, 32L, 26L, 28L,
                22L, 10L, 26L, 11L), snvs.stream().map(Call::tumorAlt).toList());
        assertEquals(16, snvs.stream().filter(c -> c.filter().equals("PASS")).count());
        assertEquals(1, snvs.stream().filter(c -> c.filter().equals("LowEVS")).count());
        for (int i = 0; i < snvs.size(); i++) {
            assertEquals(i == 6 ? 10L : 0L, snvs.get(i).normalAlt());
            assertNull(snvs.get(i).af());
        }
        List<Call> indels = calls(paired.resolve("somatic.indels.vcf"), INDEL);
        assertEquals(List.of(new Call(new Key("demo20", 1148, "C", "CTAT"), "PASS", 8L, 0L, null),
                new Call(new Key("demo20", 3664, "TC", "T"), "PASS", 20L, 0L, null)), indels);
        Path unpaired = CONTROLS.resolve("mutect2-original-control/filtered.vcf");
        assertTrue(Files.isRegularFile(unpaired));
        assertThrows(IOException.class, () -> P042Vcf.read(unpaired, MUTECT2, "NA12878", "NORMAL", c -> {}));
    }

    @Test void strelkaSelectsTierOneOfTheAlternateBaseOrIndel() throws IOException {
        List<Call> snvs = calls(write(HEADER
                + "1\t1\t.\tT\tA\t.\t.\t.\tTU:AU\t8,18:1,11\t9,19:4,14\n"
                + "1\t2\t.\tC\tG\t.\tPASS\t.\tGU\t.,12\t.\n"
                + "1\t3\t.\tA\tC\t.\tPASS\t.\tDP\t5\t9\n"), SNV);
        assertEquals(List.of(new Call(new Key("1", 1, "T", "A"), ".", 4L, 1L, null),
                new Call(new Key("1", 2, "C", "G"), "PASS", null, null, null),
                new Call(new Key("1", 3, "A", "C"), "PASS", null, null, null)), snvs);
        List<Call> indels = calls(write(HEADER
                + "1\t1\t.\tC\tCA\t.\tPASS\t.\tTIR:TOR\t0,12:5,9\t3,14:6,8\n"
                + "1\t2\t.\tGC\tG\t.\t.\t.\tTAR\t1,2\t4,5\n"), INDEL);
        assertEquals(List.of(new Call(new Key("1", 1, "C", "CA"), "PASS", 3L, 0L, null),
                new Call(new Key("1", 2, "GC", "G"), ".", null, null, null)), indels);
    }

    @Test void mixedStrelkaStreamChoosesTheRightCounterAtEachLocus() throws IOException {
        List<Call> result = calls(write(HEADER
                + "1\t1\t.\tT\tA\t.\tPASS\t.\tAU\t1,11\t4,14\n"
                + "1\t2\t.\tC\tCA\t.\tPASS\t.\tTIR\t0,12\t3,14\n"), STRELKA);
        assertEquals(List.of(new Call(new Key("1", 1, "T", "A"), "PASS", 4L, 1L, null),
                new Call(new Key("1", 2, "C", "CA"), "PASS", 3L, 0L, null)), result);
    }

    @Test void enforcesStrelkaAlleleShapesAndTierPairs() throws IOException {
        String depthOnly = "1\t3\t.\tC\tA\t.\tPASS\t.\tDP\t10\t20\n";
        for (String alleles : List.of("C\tAA", "CC\tAA", "C\tA,G")) {
            invalid(HEADER + depthOnly.replace("C\tA", alleles), SNV);
        }
        for (String alleles : List.of("C\tA", "CC\tAA", "C\tCA,CT")) {
            invalid(HEADER + depthOnly.replace("C\tA", alleles), INDEL);
        }
        for (String pair : List.of("1", "1,2,3", "-1,0", "2,NaN", "3,", ",4")) {
            invalid(HEADER + "1\t3\t.\tC\tA\t.\tPASS\t.\tAU\t0,1\t" + pair + "\n", SNV);
            invalid(HEADER + "1\t3\t.\tC\tCA\t.\tPASS\t.\tTIR\t" + pair + "\t2,3\n", INDEL);
        }
    }

    @Test void rejectsInvalidDepthsFractionsAndCardinalities() throws IOException {
        for (String ad : List.of("1", "1,2,3", "0,-1", "-1,0", "0,1.5", "1,", "0,9223372036854775808")) {
            invalid(HEADER + ROW.replace("11,0:", ad + ":"), MUTECT2);
            invalid(HEADER + ROW.replace("10,4:", ad + ":"), MUTECT2);
        }
        for (String af : List.of("-0.01", "1.00000000000000000001", "NaN", "Inf", "0.1,0.2")) {
            invalid(HEADER + ROW.replace("0.25", af), MUTECT2);
        }
        invalid(HEADER + "1\t3\t.\tC\tA,G\t.\tPASS\t.\tAD:AF\t7,2,0:.\t8,1,2:0.1\n", MUTECT2);
    }

    @Test void rejectsNonLiteralOrUnchangedAllelesAndBadCoordinates() throws IOException {
        for (String alt : List.of(".", "*", "<DEL>", "c", "C", "R", "A,", "A,,T", "A]2:10]")) {
            invalid(HEADER + ROW.replace("C\tA", "C\t" + alt), MUTECT2);
        }
        for (String ref : List.of(".", "*", "c", "R", "<DUP>")) {
            invalid(HEADER + ROW.replace("C\tA", ref + "\tA"), MUTECT2);
        }
        for (String pos : List.of("0", "-1", ".", "3.5", "2147483648")) {
            invalid(HEADER + ROW.replace("\t3\t", "\t" + pos + "\t"), MUTECT2);
        }
    }

    @Test void rejectsMalformedRowsAndRepeatedFormatKeys() throws IOException {
        invalid(HEADER + ROW.replace("\t10,4:0.25", ""), MUTECT2);
        invalid(HEADER + ROW.stripTrailing() + "\t0,0:0\n", MUTECT2);
        invalid(HEADER + ROW.replace("10,4:0.25", "10,4:0.25:99"), MUTECT2);
        invalid(HEADER + "1\t3\t.\tC\tA\t.\tPASS\t.\tAD:AD\t8,0:8,0\t7,1:7,1\n", MUTECT2);
    }

    @Test void permitsDistinctKeysAtOneLocusAndArbitraryContigOrderButRejectsReentry() throws IOException {
        String sameLocus = ROW.replace("C\tA", "C\tG");
        String nextContig = ROW.replace("1\t3\t.", "chrX\t1\t.");
        assertEquals(3, calls(write(HEADER + nextContig + ROW + sameLocus), MUTECT2).size());
        invalid(HEADER + ROW + sameLocus + ROW, MUTECT2);
        invalid(HEADER + ROW + ROW.replace("\t3\t", "\t2\t"), MUTECT2);
        invalid(HEADER + ROW + nextContig + ROW.replace("\t3\t", "\t4\t"), MUTECT2);
        invalid(HEADER + "1\t3\t.\tC\tA,A\t.\tPASS\t.\tAD:AF\t7,2,0:.\t8,1,2:0.1,0.2\n", MUTECT2);
    }

    @Test void propagatesSinkFailures() throws IOException {
        Path file = write(HEADER + ROW);
        IOException failure = new IOException("downstream failure");
        IOException thrown = assertThrows(IOException.class, () ->
                P042Vcf.read(file, MUTECT2, "TUMOR", "NORMAL", c -> { throw failure; }));
        assertSame(failure, thrown);
    }
}
