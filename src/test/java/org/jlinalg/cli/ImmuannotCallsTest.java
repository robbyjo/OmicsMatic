/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class ImmuannotCallsTest {
    private static final String HEADER = "gene\tsample\talleles1\talleles2\n";
    private static final String PREFIX = "chr6\tIPD-IMGT/HLA\ttranscript\t100\t940\t.\t+\t.\t";
    private static final String ZERO = "## gene (copy num = 0): ";
    private static final String ONE = "## gene (copy num = 1): ";
    private static final String MANY = "## gene (copy num > 1): ";
    @TempDir Path dir;

    private Path out() { return dir.resolve("converted.tsv"); }
    private String table() throws IOException { return Files.readString(out()); }

    private Path plain(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text);
    }

    private static byte[] gzip(String s) throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var gz = new GZIPOutputStream(bytes)) {
            gz.write(s.getBytes(StandardCharsets.UTF_8));
        }
        return bytes.toByteArray();
    }

    private static String call(String gene, String candidates) {
        return PREFIX + "gene_id \"G1\"; transcript_id \"T1\"; gene_name \"" + gene
                + "\"; consensus \"" + gene + "*new\"; alleles \"" + candidates
                + "\"; template_warning \"NA\"; cds_distance 0;\n";
    }

    private ImmuannotCalls.Stats convert(Path... files) throws IOException {
        return ImmuannotCalls.convert(Map.of("S", List.of(files)), out());
    }

    @Test void orderIsBySampleThenGeneButNotByAlleleOrTranscript() throws IOException {
        Path left = plain("no-sample-here", "## format: gtf\n" + MANY + "KIR3DL2\n" + ZERO + "HLA-C, HLA-B\n"
                + ONE + "HLA-A, HLA-F\n"
                + call("KIR3DL2", "KIR3DL2*0160101") + call("KIR3DL2", "KIR3DL2*001")
                + call("HLA-A", "HLA-A*02:11N, HLA-A*01:01:02Q, HLA-A*02:11N"));
        Path right = plain("not-the-sample.other", ZERO + "HLA-B\n"
                + call("KIR3DL2", "KIR3DL2*007new") + call("HLA-Z", "HLA-Z*new"));
        Map<String,List<Path>> samples = new LinkedHashMap<>();
        samples.put("S.two", List.of(left, right));
        samples.put("A", List.of(plain("S.two.2.gtf", call("MICA","MICA*010"))));
        assertEquals(new ImmuannotCalls.Stats(2, 7, 6, 1, 3, 5, 1, 0),
                ImmuannotCalls.convert(samples, out()));
        assertEquals(HEADER
                + "MICA\tA\t010\t<HAPLOID>\n"
                + "HLA-A\tS.two\t02:11N|01:01:02Q|02:11N\t<UNKNOWN>\n"
                + "HLA-B\tS.two\t<MISSING>\t<MISSING>\n"
                + "HLA-C\tS.two\t<MISSING>\t<UNKNOWN>\n"
                + "HLA-F\tS.two\t<UNKNOWN>\t<UNKNOWN>\n"
                + "HLA-Z\tS.two\t<UNKNOWN>\tnew\n"
                + "KIR3DL2\tS.two\t0160101;001\t007new\n", table());
    }

    @Test void scoreAndConsensusDoNotReplaceTheAlleleList() throws IOException {
        String attrs = "gene_name \"ignored\"; gene_name \"HLA-Y\"; consensus \"undetermined\"; "
                + "alleles \"ignored*new\"; cds_distance 5; alleles   \"HLA-X*10:01:new,HLA-Y*03:09\"  ;";
        var stats = convert(plain("first", PREFIX + attrs));
        assertEquals(1, stats.ambiguous());
        assertEquals(HEADER + "HLA-Y\tS\t10:01:new|03:09\t<HAPLOID>\n", table());
    }

    @Test void retainFourCopiesAndLongTiedCandidateList() throws IOException {
        String series = String.join(",", java.util.Collections.nCopies(98, "HLA-A*01:02:03:04"));
        var stats = convert(plain("many", MANY + "HLA-A\n" + call("HLA-A", series)
                + call("HLA-A","HLA-A*04") + call("HLA-A","HLA-A*03") + call("HLA-A","HLA-A*02")));
        assertEquals(new ImmuannotCalls.Stats(1, 1, 4, 1, 0, 0, 1, 0), stats);
        assertEquals(HEADER + "HLA-A\tS\t" + "01:02:03:04|".repeat(97) + "01:02:03:04;04;03;02\t<HAPLOID>\n", table());
    }

    @Test void declaredGenesContributeEvenWhenNoConsensusExists() throws IOException {
        Path first = plain("a", ONE + "HLA-C\n" + ZERO + "HLA-A\n"
                + PREFIX + "gene_name \"HLA-C\"; transcript_id \"T\";\n"
                + PREFIX + "gene_name \"C4A\"; size \"L\";\n"
                + call("HLA-A", "HLA-A*02").replace("\ttranscript\t","\texon\t"));
        Path second = plain("b", ZERO + "KIR2DL1\n");
        assertEquals(new ImmuannotCalls.Stats(1, 3, 0, 0, 2, 4, 0, 0), convert(first, second));
        assertEquals(HEADER + "HLA-A\tS\t<MISSING>\t<UNKNOWN>\n"
                + "HLA-C\tS\t<UNKNOWN>\t<UNKNOWN>\nKIR2DL1\tS\t<UNKNOWN>\t<MISSING>\n", table());
    }

    @Test void emptySecondAnnotationHasHaploidSemantics() throws IOException {
        var stats = convert(plain("left", ZERO + "HLA-C\n"), plain("right", "# comment\n"));
        assertEquals(new ImmuannotCalls.Stats(1, 1, 0, 0, 1, 0, 1, 1), stats);
        assertEquals(HEADER + "HLA-C\tS\t<MISSING>\t<HAPLOID>\n", table());
    }

    @Test void emptyFirstAnnotationLeavesTheOtherHaplotypeInPlace() throws IOException {
        var stats = convert(plain("left", ""), plain("right", call("HLA-B", "HLA-B*11:02N")));
        assertEquals(new ImmuannotCalls.Stats(1, 1, 1, 0, 0, 1, 0, 1), stats);
        assertEquals(HEADER + "HLA-B\tS\t<UNKNOWN>\t11:02N\n", table());
    }

    @Test void noGeneEntriesGiveOnlyTheHeader() throws IOException {
        assertEquals(new ImmuannotCalls.Stats(1, 0, 0, 0, 0, 0, 0, 2),
                convert(plain("a", "## format: gtf\n"), plain("b", "")));
        assertEquals(HEADER, table());
    }

    @Test void gzipMagicMultipleMembersAndLineEndings() throws IOException {
        var stream = new ByteArrayOutputStream();
        stream.write(gzip(ONE + "HLA-C\r\n"));
        stream.write(gzip(call("HLA-C","HLA-C*10:01").stripTrailing()));
        Path first = Files.write(dir.resolve("input.data"), stream.toByteArray());
        Path second = Files.write(dir.resolve("other.gtf.gz"), gzip(ZERO + "HLA-C\n"));
        assertEquals(new ImmuannotCalls.Stats(1, 1, 1, 0, 1, 0, 0, 0), convert(first, second));
        assertEquals(HEADER + "HLA-C\tS\t10:01\t<MISSING>\n", table());
    }

    @Test void lineOrderIncludesRepeatedHeaderInitialization() throws IOException {
        var stats = convert(plain("g", ZERO + "HLA-A\n" + ONE + "HLA-A\n" + call("HLA-A", "HLA-A*01")));
        assertEquals(1, stats.transcripts());
        assertEquals(HEADER + "HLA-A\tS\t01\t<HAPLOID>\n", table());
    }

    @ParameterizedTest
    @ValueSource(strings={"missing", "crc", "short", "garbage", "plain", "encoding"})
    void neverPublishPartialResultsOnInputFailure(String failure) throws IOException {
        Path bad = dir.resolve("bad.gtf.gz");
        String text = call("HLA-B","HLA-B*08:02");
        byte[] data = gzip(text);
        switch (failure) {
            case "crc" -> { data[data.length - 8] ^= 1; Files.write(bad, data); }
            case "short" -> Files.write(bad, java.util.Arrays.copyOf(data, data.length - 1));
            case "garbage" -> Files.write(bad, java.util.Arrays.copyOf(data, data.length + 1));
            case "plain" -> Files.writeString(bad, text);
            case "encoding" -> { bad = dir.resolve("bad.gtf"); Files.write(bad, new byte[]{(byte) 0x80}); }
            default -> assertFalse(Files.exists(bad));
        }
        var samples = Map.of("A", List.of(plain("ok", text)), "Z", List.of(bad));
        assertThrows(IOException.class, () -> ImmuannotCalls.convert(samples, out()));
        assertFalse(Files.exists(out()));
    }

    @ParameterizedTest
    @ValueSource(strings={
            "\n", "chr6\tIPD\ttranscript\n", "## gene (copy num = 0)", ZERO, ONE + "HLA-B,",
            PREFIX + "consensus \"HLA-A*new\"; alleles \"HLA-A*01\";",
            PREFIX + "gene_name \"HLA-A\"; consensus \"HLA-A*new\";",
            PREFIX + "gene_name \"HLA-A\"; consensus \"\"; alleles \"HLA-A*01\";",
            PREFIX + "gene_name \"HLA-A\"; consensus \"HLA-A*01,HLA-A*02\"; alleles \"HLA-A*01\";",
            PREFIX + "gene_name \"HLA-A\"; consensus \"HLA-A*new\"; alleles \"01\";",
            PREFIX + "gene_name \"HLA-A\"; consensus \"HLA-A*new\"; alleles \"HLA-A*01,\";",
            PREFIX + "gene_name \"HLA-A\"; consensus \"HLA-A*new\"; alleles \"HLA-A*\";",
            PREFIX + "gene_name \"HLA-A\"; consensus \"HLA-A*new\"; alleles \"HLA-A*01|02\";"
    })
    void failOnMalformedComparisonRows(String bad) throws IOException {
        Path src = plain("bad", bad);
        assertThrows(IOException.class, () -> convert(src));
        assertFalse(Files.exists(out()));
    }

    @Test void incompatibleZeroCopyHeaderAndCall() throws IOException {
        Path src = plain("bad", ZERO + "HLA-B\n" + call("HLA-B", "HLA-B*01"));
        assertThrows(IOException.class, () -> convert(src));
        assertFalse(Files.exists(out()));
    }

    @Test void explicitSampleAndHaplotypeCountRequired() throws IOException {
        Path path = plain("gtf", ZERO + "HLA-C\n");
        assertThrows(IOException.class, () -> convert());
        assertThrows(IOException.class, () -> convert(path,path,path));
        assertThrows(IOException.class, () -> ImmuannotCalls.convert(Map.of("x\ty", List.of(path)), out()));
        assertThrows(IOException.class, () -> ImmuannotCalls.convert(Map.of(" ", List.of(path)), out()));
        assertFalse(Files.exists(out()));
    }

    @Test void protectExistingTable() throws IOException {
        Path path = plain("gtf", ZERO + "HLA-C\n");
        Files.writeString(out(), "keep");
        assertThrows(FileAlreadyExistsException.class, () -> convert(path));
        assertEquals("keep", table());
    }
}
