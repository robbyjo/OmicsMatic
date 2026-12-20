/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ReadHapsMarkersTest {
    private static final String VERSION = "##fileformat=VCFv4.2\n";
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCase\n";
    private static final String PASS = "0/1:40,0,40";
    private static final SAMSequenceDictionary DICTIONARY = new SAMSequenceDictionary(List.of(
            new SAMSequenceRecord("chr2", 500), new SAMSequenceRecord("chr10", 500),
            new SAMSequenceRecord("chrX", 500)));

    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private static String row(String chrom, int pos, String id, String ref, String alt, String format, String call) {
        return chrom + "\t" + pos + "\t" + id + "\t" + ref + "\t" + alt + "\t.\tq10\t.\t" + format + "\t" + call + "\n";
    }

    private static String snp(int pos, String call) {
        return row("chr2", pos, ".", "A", "G", "GT:PL", call);
    }

    private ReadHapsMarkers.Panel load(String reliable, String rows, int minPL) throws IOException {
        return ReadHapsMarkers.load(Files.writeString(dir.resolve("positions"), reliable),
                Files.writeString(dir.resolve("calls.vcf"), VERSION + HEADER + rows), minPL, DICTIONARY, warnings);
    }

    @Test void coordinateConversionAndExactConfidenceBoundaryAcrossCompressedBlocks() throws Exception {
        Path reliable = dir.resolve("positions");
        try (var out = new GZIPOutputStream(Files.newOutputStream(reliable))) {
            out.write(" chr2  1 \r\nchr2\t500\r\n\r\nchrX 3\r\nchr10 10".getBytes(StandardCharsets.UTF_8));
        }
        String calls = VERSION + "##contig=<ID=chr2,description=\"x,y\",length=500>\n" + HEADER
                + row("chr10", 10, "rs10", "c", "t", "GT:GQ:PL:DP", "0|1:2:40,83,40:1")
                + snp(1, PASS)
                + row("chr2", 2, ".", "G", "T", "DP", "27")
                + row("chr2", 500, "rs5;rs6", "C", "G", "GT:PL:DP", "0/1:75,1,40");
        Path vcf = dir.resolve("calls");
        try (var out = new BlockCompressedOutputStream(vcf.toFile())) {
            byte[] bytes = calls.replace("\n", "\r\n").stripTrailing().getBytes(StandardCharsets.UTF_8);
            out.write(bytes, 0, bytes.length - 6);
            out.flush();
            out.write(bytes, bytes.length - 6, 6);
        }
        var panel = ReadHapsMarkers.load(reliable, vcf, 40, DICTIONARY, warnings);
        assertEquals("Case", panel.sample());
        assertEquals(4, panel.requested());
        assertEquals(3, panel.selected());
        assertEquals(List.of("chr10", "chr2", "chrX"), List.copyOf(panel.contigs().keySet()));
        assertEquals(List.of(new ReadHapsPairs.Marker(9, "rs10", 'C', 'T')), panel.contigs().get("chr10"));
        assertEquals(List.of(new ReadHapsPairs.Marker(0, "chr2:1", 'A', 'G'),
                new ReadHapsPairs.Marker(499, "rs5;rs6", 'C', 'G')), panel.contigs().get("chr2"));
        assertEquals(List.of(), panel.contigs().get("chrX"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("absent")));
        assertThrows(UnsupportedOperationException.class, () -> panel.contigs().clear());
        assertThrows(UnsupportedOperationException.class, () -> panel.contigs().get("chr2").clear());
    }

    @Test void keepsOnlyForwardCallsPassingBothHomozygoteLikelihoods() throws IOException {
        String calls = snp(1, "1/0:80,0,80") + snp(2, "1|0:40,0,40") + snp(3, "0/0:40,0,40")
                + snp(4, "1|1:40,0,40") + snp(5, "0/1:39,0,99") + snp(6, "0|1:99,0,39");
        var panel = load("chr2 1\nchr2 2\nchr2 3\nchr2 4\nchr2 5\nchr2 6", calls, 40);
        assertEquals(0, panel.selected());
        assertTrue(panel.contigs().get("chr2").isEmpty());
        assertTrue(warnings.stream().anyMatch(w -> w.startsWith("2 reverse")));
        assertTrue(warnings.stream().anyMatch(w -> w.startsWith("2 homozygous")));
        assertTrue(warnings.stream().anyMatch(w -> w.startsWith("2 heterozygotes")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("No reliable SNPs")));
        assertEquals(1, load("chr2 1", snp(1, "0/1:0,0,0"), 0).selected());
    }

    @Test void countsMissingCallsAndUnsupportedRowsWithoutSubstitutingGenotypes() throws IOException {
        StringBuilder calls = new StringBuilder(), targets = new StringBuilder();
        int pos = 0;
        for (String call : List.of(".", "./.", ".|1:.", "0/1", "0/1:.", "0|1:-", "1:0,40")) {
            calls.append(snp(++pos, call));
        }
        for (String alt : List.of("T,C", "AT", "<DEL>", "*", ".", "N")) {
            calls.append(row("chr2", ++pos, ".", "A", alt, "DP", "10"));
        }
        calls.append(snp(++pos, PASS));
        for (int i = 1; i <= pos; i++) targets.append("chr2 ").append(i).append('\n');
        var panel = load(targets.toString(), calls.toString(), 40);
        assertEquals(14, panel.requested());
        assertEquals(1, panel.selected());
        assertEquals(13, panel.contigs().get("chr2").get(0).pos());
        assertTrue(warnings.stream().anyMatch(w -> w.startsWith("6 ") && w.contains("missing")));
        assertTrue(warnings.stream().anyMatch(w -> w.startsWith("7 ") && w.contains("diploid")));
    }

    @Test void advancesSparseTargetsAcrossVectorGrowth() throws IOException {
        StringBuilder targets = new StringBuilder(), calls = new StringBuilder();
        for (int i = 1; i <= 500; i++) {
            if ((i & 1) == 0) targets.append("chr2 ").append(i).append('\n');
            if (i % 5 == 0) calls.append(snp(i, PASS));
        }
        var panel = load(targets.toString(), calls.toString(), 40);
        assertEquals(250, panel.requested());
        assertEquals(50, panel.selected());
        assertEquals(499, panel.contigs().get("chr2").get(49).pos());
    }

    @Test void rejectsMalformedRequestedDiploidGenotypesAndFormats() {
        for (String call : List.of("0~1:40,0,40", "0/2:40,0,40", "0/1:40,0", "0/1:40,.,40",
                "0/1:40,-1,40", "0/1:40,0,40,0", "0/1:40,0,2147483648", "0/1:40,0,40:0", "0/1:")) {
            assertThrows(IOException.class, () -> load("chr2 1", snp(1, call), 40), call);
        }
        for (String format : List.of("GT:DP", "PL:GT", "GT:PL:PL", "GT::PL", ".")) {
            assertThrows(IOException.class, () -> load("chr2 1",
                    row("chr2", 1, ".", "G", "A", format, PASS), 40), format);
        }
        assertThrows(IOException.class, () -> load("chr2 1", row("chr2", 1, ".", "A", "a", "GT:PL", PASS), 40));
        assertThrows(IOException.class, () -> load("chr2 1", snp(1, PASS), -1));
    }

    @Test void requiresValidUniqueCoordinatesInBothInputsEvenOutsideTargets() {
        for (String positions : List.of("", "chr2", "chr2 1 x", "2 1", "chr2 501", "chr2 -1", "chr2 0",
                "chr2 2147483648", "chr2 2\nchr2 1", "chr2 1\nchr2 1", "chr2 1\nchr10 1\nchr2 2")) {
            assertThrows(IOException.class, () -> load(positions, snp(1, PASS), 40), positions);
        }
        for (String rows : List.of(snp(0, PASS), snp(501, PASS), snp(1, PASS) + snp(1, PASS),
                snp(3, PASS) + snp(2, PASS), row("2", 1, ".", "G", "A", "GT:PL", PASS),
                snp(1, PASS) + row("chrX", 1, ".", "G", "A", "GT:PL", PASS) + snp(2, PASS),
                snp(1, PASS).stripTrailing() + "\textra", "chr2\t1\t.")) {
            assertThrows(IOException.class, () -> load("chr2 10", rows, 40), rows);
        }
    }

    @Test void rejectsAmbiguousSamplesAndContigDeclarations() throws IOException {
        Path reliable = Files.writeString(dir.resolve("positions"), "chr2 1");
        String contig = "##contig=<ID=chr2,length=500>\n";
        for (String header : List.of(HEADER, VERSION, VERSION + HEADER.replace("Case", "Case\tCase2"),
                VERSION + HEADER.replace("Case", "."), VERSION + HEADER.replace("Case", ""),
                VERSION + HEADER.replace("Case", "sample name"), VERSION + contig + contig + HEADER,
                VERSION + contig.replace("500", "499") + HEADER, VERSION + contig.replace("chr2", "2") + HEADER)) {
            Path vcf = Files.writeString(dir.resolve("bad.vcf"), header + snp(1, PASS));
            assertThrows(IOException.class, () -> ReadHapsMarkers.load(reliable, vcf, 40, DICTIONARY, warnings), header);
        }
    }
}
