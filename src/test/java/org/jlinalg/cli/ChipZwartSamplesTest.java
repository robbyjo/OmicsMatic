/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class ChipZwartSamplesTest {
    private static final String HEADER = "target_id\tinput_id\tmode\ttarget_r1\ttarget_r2\tinput_r1\tinput_r2\n";
    private static final String ROW = "GR.1\tcontrol A\tnarrow\ta1.gz\ta2.gz\tc1.gz\tc2.gz\n";
    private static final String SECOND = "GR.10\tcontrol A\tbroad\tb1.gz\tb2.gz\tc1.gz\tc2.gz\n";
    private static final String NAME = "A01260:32:HLC3YDRXY:1:1101:1036:1000:GATTCTCAA";
    private static final String ENA = "SRR28152542.1 " + NAME;

    @TempDir Path root;
    private Path dir, sheet, stage;
    private final List<String> warnings = new ArrayList<>();

    @BeforeEach void setup() throws IOException {
        dir = Files.createDirectory(root.resolve("input files"));
        stage = Files.createDirectory(root.resolve("stage"));
        sheet = Files.writeString(dir.resolve("sheet.tsv"), HEADER + ROW);
        for (String library : List.of("a", "b", "c"))
            for (int i = 1; i <= 2; i++)
                write(library + i, record(library + ":ACGT/" + i));
    }

    private static String record(String id) {
        return "@" + id + "\nAGCNT\n+\nI@!~+\n";
    }

    private void write(String stem, String... members) throws IOException {
        Path p = dir.resolve(stem + ".gz");
        Files.deleteIfExists(p);
        for (String member : members)
            try (var out = new GZIPOutputStream(Files.newOutputStream(p, StandardOpenOption.CREATE, StandardOpenOption.APPEND))) {
                out.write(member.getBytes(UTF_8));
            }
    }

    private static String sha(Path p) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(p)));
    }

    private Path dest(String alias, int mate) {
        return stage.resolve("reads/" + alias + "_R" + mate + ".fastq.gz");
    }

    private String read(String alias, int mate) throws IOException {
        try (var in = new GZIPInputStream(Files.newInputStream(dest(alias, mate)))) {
            return new String(in.readAllBytes(), UTF_8);
        }
    }

    private ChipZwartSamples.Prepared prepare(String umi) throws IOException {
        return ChipZwartSamples.prepare(sheet, umi, stage, warnings);
    }

    private void rejected(String umi) throws IOException {
        assertThrows(IOException.class, () -> prepare(umi));
        try (var contents = Files.list(stage)) {
            assertTrue(contents.toList().isEmpty(), "No partial staged samples or metadata");
        }
    }

    @Test void oneInputCanServeTwoTargetsWithoutDoubleCounting() throws Exception {
        Files.writeString(sheet, HEADER + ROW + SECOND.replace("c1.gz", "./c1.gz"));
        write("a1", record("one:AAAA/1"), record("two:TNNG/1"));
        write("a2", record("one:AAAA/2") + record("two:TNNG/2"));
        var prepared = prepare("present");
        assertEquals(4, prepared.readPairs());
        assertEquals(List.of("T000001", "I000001", "T000002"), prepared.samples());
        assertEquals(List.of(new ChipZwartSamples.Pair("T000001", "I000001", "narrow"),
                new ChipZwartSamples.Pair("T000002", "I000001", "broad")), prepared.pairs());
        assertEquals("target_id\tinput_id\tbroad\nT000001\tI000001\tFALSE\nT000002\tI000001\tTRUE\n",
                Files.readString(stage.resolve("pairs.tsv")));
        List<String> map = Files.readAllLines(stage.resolve("id-map.tsv"));
        assertEquals(4, map.size());
        assertEquals("original_id\talias\trole\tread_pairs\tr1_sha256\tr2_sha256", map.get(0));
        assertEquals("GR.1\tT000001\ttarget\t2\t" + sha(dir.resolve("a1.gz")) + "\t" + sha(dir.resolve("a2.gz")), map.get(1));
        assertTrue(map.get(2).startsWith("control A\tI000001\tinput\t1\t"));
        assertTrue(map.get(3).startsWith("GR.10\tT000002\ttarget\t1\t"));
        assertEquals(-1L, Files.mismatch(dir.resolve("a1.gz"), dest("T000001", 1)));
        assertEquals(-1L, Files.mismatch(dir.resolve("c2.gz"), dest("I000001", 2)));
        try (var files = Files.list(stage.resolve("reads"))) {
            assertEquals(6, files.count());
        }
        assertTrue(warnings.isEmpty());
    }

    @Test void inputAliasesDoNotReuseTargetNumbering() throws IOException {
        write("d1", record("D/1"));
        write("d2", record("D/2"));
        Files.writeString(sheet, HEADER + ROW + SECOND.replace("control A", "control B")
                .replace("c1.gz", "d1.gz").replace("c2.gz", "d2.gz"));
        assertEquals(List.of("T000001", "I000001", "T000002", "I000002"), prepare("absent").samples());
    }

    @Test void noImplicitHeaderTransformation() throws IOException {
        write("a1", record(ENA + "/1"));
        write("a2", record(ENA + "/2"));
        prepare("absent");
        assertEquals(record(ENA + "/1"), read("T000001", 1));
        assertEquals(record(ENA + "/2"), read("T000001", 2));
        assertEquals(1, warnings.stream().filter(s -> s.contains("ENA/SRA") && s.contains("--umi absent")
                && s.contains("first token") && s.contains("optical duplicate")).count());
    }

    @ParameterizedTest
    @ValueSource(strings={"absent", "present"})
    void stagedReadsAreIndependentValidatedCopies(String mode) throws Exception {
        write("a1", record("first:AG/1"), record("second:CT/1"));
        write("a2", record("first:AG/2"), record("second:CT/2"));
        prepare(mode);
        assertTrue(warnings.isEmpty());
        for (int mate = 1; mate <= 2; mate++) {
            Path original = dir.resolve("a" + mate + ".gz");
            Path copy = dest("T000001", mate);
            assertFalse(Files.isSymbolicLink(copy));
            assertFalse(Files.isSameFile(original, copy));
            assertEquals(-1L, Files.mismatch(original, copy));
            String before = sha(original);
            Files.writeString(original, "modified after validation");
            assertEquals(before, sha(copy));
        }
    }

    @ParameterizedTest
    @ValueSource(strings={"N", "A", "AGTNN", "TCAGTACGTGCTACGTACGTCATGTTCCTA"})
    void enaDoesNotInferOrRequireOneUmiLength(String umi) throws IOException {
        String id = "M01234_12:0004:F-A1:2:1101:013:002:" + umi;
        for (String library : List.of("a", "c"))
            for (int mate = 1; mate <= 2; mate++)
                write(library + mate, record("DRR456.99 " + id + "/" + mate));
        prepare("ena");
        assertEquals(record(id + "/1"), read("T000001", 1));
        assertEquals(record(id + "/2"), read("I000001", 2));
    }

    @ParameterizedTest
    @ValueSource(strings={"barcode:ACGT", "1:N:0:ACGT", ":1:F:1:1201:12:35:A", "M::F:1:1201:12:35:A",
            "M:1::1:1201:12:35:A", "M:S:F:1:1201:12:35:A", "M:1:F::1201:12:35:A",
            "M:1:F:L:1201:12:35:A", "M:1:F:1:tile:12:35:A", "M:1:F:1:1201:12x:35:A",
            "M:1:F:1:1201:12:-35:A", "M:1:F:1:1201:12:A", "M:1:F:1:1201:12:35:42:A",
            "M:1:F:1:1201:12:35:", "M:1:F:1:1201:12:35:A-G", "M:1:F/2:1:1201:12:35:A"})
    void matchingSuffixesAloneDoNotEstablishAnIlluminaName(String bad) throws IOException {
        for (int mate = 1; mate <= 2; mate++) {
            write("a" + mate, record("SRR1234.5 " + bad + "/" + mate));
            write("c" + mate, record(ENA + "/" + mate));
        }
        var error = assertThrows(IOException.class, () -> prepare("ena"));
        assertTrue(error.getMessage().contains("Sample GR.1, read pair 1"));
    }

    @Test void matchedCasavaNamesAndOptionalSuffixes() throws IOException {
        write("a1", record(NAME + " 1:N:0:GCT"));
        write("a2", record(NAME + " 2:N:0:GCT"));
        assertEquals(2, prepare("present").readPairs());
        assertEquals(record(NAME + " 2:N:0:GCT"), read("T000001", 2));
    }

    @Test void enaRestoresExactSecondTokensAndRetainsOriginalHashes() throws Exception {
        for (int mate = 1; mate <= 2; mate++) {
            write("a" + mate, record(ENA + "/" + mate).replace("\n", "\r\n"));
            String original = "ERR123.99/" + mate + " " + NAME + "/" + mate;
            write("c" + mate, record(original).replace("\n+\n", "\n+" + original + "\n"));
        }
        String first = sha(dir.resolve("a1.gz")), second = sha(dir.resolve("a2.gz"));
        var prepared = prepare("ena");
        assertEquals(2, prepared.readPairs());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("ENA") && s.contains("Verify") && s.contains("UMI")));
        for (int mate = 1; mate <= 2; mate++) {
            assertEquals(record(NAME + "/" + mate), read("T000001", mate));
            assertEquals(record(NAME + "/" + mate).replace("\n+\n", "\n+" + NAME + "/" + mate + "\n"),
                    read("I000001", mate));
        }
        assertEquals(first, sha(dir.resolve("a1.gz")));
        assertEquals(second, sha(dir.resolve("a2.gz")));
        assertTrue(Files.readString(stage.resolve("id-map.tsv")).contains("\t" + first + "\t" + second + "\n"));
    }

    @Test void compressedStreamMaySpanBuffersAndMembers() throws IOException {
        String first = record("x/1").repeat(4800), second = record("x/2").repeat(4800);
        write("a1", first.substring(0, 35000), first.substring(35000));
        write("a2", second);
        assertEquals(4801, prepare("absent").readPairs());
        assertEquals(first, read("T000001", 1));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "target\tinput\n", HEADER, HEADER + "\n", HEADER + ROW + ROW,
            HEADER + ROW + SECOND + "bad\n", HEADER + "A\tB\tnarrow\ta1.gz\ta2.gz\tc1.gz\n",
            HEADER + "A\tB\tnarrow\ta1.gz\ta2.gz\tc1.gz\tc2.gz\tother\n"})
    void invalidSheet(String contents) throws IOException {
        Files.writeString(sheet, contents);
        rejected("absent");
    }

    @ParameterizedTest
    @ValueSource(strings={"A\tA\tnarrow", "control A\tGR.1\tnarrow", "GR.1\tB\tnarrow",
            " GR\tC\tnarrow", "GR\t\tbroad", "X\tY\tunknown", "X\tY\tTRUE"})
    void rejectInvalidOrCollidingIdsAndModes(String columns) throws IOException {
        Files.writeString(sheet, HEADER + ROW + columns + "\tb1.gz\tb2.gz\tc1.gz\tc2.gz\n");
        rejected("absent");
    }

    @ParameterizedTest
    @ValueSource(strings={"b1.gz\tb1.gz\tc1.gz\tc2.gz", "a2.gz\tb2.gz\tc1.gz\tc2.gz",
            "b1.gz\tb2.gz\tc2.gz\tc1.gz", "b1.gz\tb2.gz\tc1.gz\tb2.gz",
            "c1.gz\tb2.gz\tc1.gz\tc2.gz", "b1.gz\tb2.gz\tmissing.gz\tc2.gz"})
    void conflictingLibraryAssignments(String paths) throws IOException {
        Files.writeString(sheet, HEADER + ROW + "GR.10\tcontrol A\tbroad\t" + paths + "\n");
        rejected("absent");
    }

    @Test void sameFilesCannotBeRelabelledAsDifferentControls() throws IOException {
        Files.writeString(sheet, HEADER + ROW + SECOND.replace("control A", "control B"));
        rejected("absent");
    }

    @Test void existingOutputsAreNeverReplaced() throws IOException {
        Path keep = Files.writeString(stage.resolve("pairs.tsv"), "existing\n");
        assertThrows(FileAlreadyExistsException.class, () -> prepare("absent"));
        assertEquals("existing\n", Files.readString(keep));
        assertFalse(Files.exists(stage.resolve("reads")));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "auto", "ENA", "umi", "unknown"})
    void noUmiGuessing(String mode) throws IOException {
        rejected(mode);
    }

    @ParameterizedTest
    @ValueSource(strings={"", "x\nAGCNT\n+\nIIIII\n", "@\nAGCNT\n+\nIIIII\n", "@a:ACGT/1\n\n+\n\n",
            "@a:ACGT/1\nAGCNT\n+", "@a:ACGT/1\nAGCNT\n-\nIIIII\n", "@a:ACGT/1\nAGCNT\n+other\nIIIII\n",
            "@a:ACGT/1\nAGCNT\n+\nIIII\n", "@a:ACGT/1\nAGCNT\n+\nIII I\n", "@a:ACGT/1\nAGCNT\n+\nIII\u007fI\n",
            "@a:ACGT/1\nAGCNT\n+\nIIIIII\n", "@a:ACGT/1\nAG?NT\n+\nIIIII\n", "@a:ACGT/1\nAC\nGT\n+\nIIII\n"})
    void malformedFastq(String raw) throws IOException {
        write("a1", raw);
        rejected("absent");
    }

    @Test void noEmptyPair() throws IOException {
        write("a1", "");
        write("a2", "");
        rejected("absent");
    }

    @Test void noTruncationOfLongerMate() throws IOException {
        write("c2", record("c:ACGT/2") + record("extra/2"));
        rejected("present");
    }

    @Test void trailingJunkIsNotDiscarded() throws IOException {
        Files.write(dir.resolve("c2.gz"), new byte[]{0x41,0x42}, StandardOpenOption.APPEND);
        rejected("absent");
    }

    @Test void requireActualGzip() throws IOException {
        Files.writeString(dir.resolve("a1.gz"), record("a:ACGT/1"));
        rejected("absent");
    }

    @Test void badChecksumInLastSample() throws IOException {
        Path file = dir.resolve("c2.gz");
        byte[] bytes = Files.readAllBytes(file);
        bytes[bytes.length - 8] ^= 1;
        Files.write(file, bytes);
        rejected("absent");
    }

    @ParameterizedTest
    @ValueSource(strings={"noColon", "read:", ":ACGT", "x:1234", "name:NNNN-A", "id:actg", ENA})
    void requireTerminalUmiInFirstToken(String name) throws IOException {
        write("a1", record(name + "/1"));
        write("a2", record(name + "/2"));
        rejected("present");
    }

    @ParameterizedTest
    @ValueSource(strings={"a:ACGT/1", "a:ACGT/3", "a:ACGT", "a:ACGN/2", "another:ACGT/2",
            "a:ACGT/2 1:N:0:index", "a:ACGT/2 2:N:0:index"})
    void mismatchedMateOrUmi(String id2) throws IOException {
        write("a2", record(id2));
        rejected("present");
    }

    @ParameterizedTest
    @ValueSource(strings={NAME + "/2", ENA, ENA + "/1", ENA + "/2 comment", "SRR28152542.2 " + NAME + "/2",
            "SRR28152542.1 X:1:GATTCTCAA/2", "SRR28152542.1 " + NAME + "N/2", "SRR28152542.1 X:123/2"})
    void rejectAmbiguousOrMismatchedEnaMate(String bad) throws IOException {
        for (int mate = 1; mate <= 2; mate++) write("c" + mate, record(ENA + "/" + mate));
        write("a1", record(ENA + "/1"));
        write("a2", record(bad));
        rejected("ena");
    }

    @ParameterizedTest
    @ValueSource(strings={"run.1", "SRR.1", "DRR12", "ERR12.", "SRR1.foo", "SRR1234.1.1"})
    void requireConventionalEnaWrapper(String wrapper) throws IOException {
        for (String library : List.of("a", "c"))
            for (int mate = 1; mate <= 2; mate++)
                write(library + mate, record(wrapper + " " + NAME + "/" + mate));
        rejected("ena");
    }
}
