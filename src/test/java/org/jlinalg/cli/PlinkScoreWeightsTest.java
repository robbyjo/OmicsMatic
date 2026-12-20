/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class PlinkScoreWeightsTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final String GOOD = "2 rs1 100 A G 2.5e-3\n";
    private static final String MISSING = "2 missing 100 T C -0.1\n";
    private static final Map<String, PlinkDosageReports.Marker> PANEL = Map.of(
            "rs1", new PlinkDosageReports.Marker("2", "100", "G", "A"),
            "pal", new PlinkDosageReports.Marker("2", "123", "C", "G"),
            "ins", new PlinkDosageReports.Marker("2", "240", "T", "TCC"));

    private int prepare(String rows, boolean skip) throws IOException {
        return PlinkScoreWeights.prepare(Files.writeString(dir.resolve("input"), rows), 2, PANEL, skip, dir, warnings);
    }

    @Test void preservesRowOrderAlleleAndNumericTextAcrossOrientations() throws IOException {
        assertEquals(3, prepare("  2\tpal\t123 C   G -1.030400e-04 \n" + GOOD + "2 ins 240 TCC T -0\n", false));
        assertEquals("ID\tA1\tBETA\npal\tC\t-1.030400e-04\nrs1\tA\t2.5e-3\nins\tTCC\t-0\n",
                Files.readString(dir.resolve("weights.tsv")));
        assertEquals(List.of("CHR\tID\tBP\tA1\tA2\tBETA\tREF\tALT\tSTATUS\tREASON",
                "2\tpal\t123\tC\tG\t-1.030400e-04\tC\tG\tUSED\tA1_REF",
                "2\trs1\t100\tA\tG\t2.5e-3\tG\tA\tUSED\tA1_ALT",
                "2\tins\t240\tTCC\tT\t-0\tT\tTCC\tUSED\tA1_ALT"),
                Files.readAllLines(dir.resolve("weight-audit.tsv")));
        assertTrue(warnings.isEmpty());
    }

    @Test void compressedInputWithAbsentMarkersKeepsTheirAuditOrder() throws IOException {
        Path path = dir.resolve("post.txt.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(path))) {
            gz.write((MISSING + GOOD + "2 other 10 A T +.25").getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(1, PlinkScoreWeights.prepare(path, 2, PANEL, true, dir, warnings));
        assertEquals("ID\tA1\tBETA\nrs1\tA\t2.5e-3\n", Files.readString(dir.resolve("weights.tsv")));
        assertEquals(List.of("CHR\tID\tBP\tA1\tA2\tBETA\tREF\tALT\tSTATUS\tREASON",
                "2\tmissing\t100\tT\tC\t-0.1\t.\t.\tSKIPPED\tABSENT_ID",
                "2\trs1\t100\tA\tG\t2.5e-3\tG\tA\tUSED\tA1_ALT",
                "2\tother\t10\tA\tT\t+.25\t.\t.\tSKIPPED\tABSENT_ID"),
                Files.readAllLines(dir.resolve("weight-audit.tsv")));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("Skipped 2"));
        assertTrue(warnings.get(0).contains("weight-audit.tsv"));
    }

    @Test void absentMarkerFailsByDefault() {
        var error = assertThrows(IOException.class, () -> prepare(GOOD + MISSING, false));
        assertTrue(error.getMessage().contains("row 2"));
        assertTrue(error.getMessage().contains("missing"));
    }

    @ParameterizedTest @ValueSource(strings = {"", MISSING})
    void requireAtLeastOneMatch(String input) {
        assertThrows(IOException.class, () -> prepare(input, true));
    }

    @ParameterizedTest @ValueSource(strings = {GOOD, MISSING + MISSING, "2 . 100 A G 1", "2 NA 100 A G 1",
            "2 #comment 100 A G 1", "2 bad\u00a0id 100 A G 1", "CHR ID BP A1 A2 BETA", "\n",
            "2 missing 1 A T", "2 missing 1 A T 1 2", "X missing 123 A G 1", "3 missing 123 A G 1",
            "2 missing 1.5 A G 1", "2 missing 0 A G 1", "2 missing -2 A G 1", "2 missing 2147483648 A G 1",
            "2 missing 10 A A 1", "2 missing 10 A . 1", "2 missing 10 A 0 1", "2 missing 10 A C,G 1",
            "2 missing 10 a g 1", "2 missing 10 N G 1", "2 pal 124 C G 1", "2 pal 123 C T 1",
            "2 pal 123 T C 1", "2 ins 240 A AGG 1"})
    void skipAbsentNeverExcusesInvalidRows(String bad) {
        assertThrows(IOException.class, () -> prepare(GOOD + bad, true));
    }

    @ParameterizedTest @ValueSource(strings = {"NaN", "Infinity", "-Infinity", "1e400", "1e-500",
            "0x1.0p1", "12D", ".5f", ".", "NA", "1,2", "2z"})
    void invalidBetaFailsEvenForAbsentIds(String bad) {
        var error = assertThrows(IOException.class, () -> prepare(GOOD + "2 missing 150 C A " + bad, true));
        assertTrue(error.getMessage().contains("BETA"));
    }

    @ParameterizedTest @ValueSource(ints = {0, -1, 23})
    void requireAutosome(int chromosome) throws IOException {
        Path input = Files.writeString(dir.resolve("input"), GOOD);
        assertThrows(IOException.class, () -> PlinkScoreWeights.prepare(input, chromosome, PANEL, false, dir, warnings));
    }

    @Test void panelChromosomeMustAgreeEvenWhenIdAndPositionMatch() throws IOException {
        Path pvar = Files.writeString(dir.resolve("panel.pvar"), "#CHROM\tPOS\tID\tREF\tALT\n3\t100\trs1\tG\tA\n");
        var markers = PlinkDosageReports.markers(pvar, false);
        Path input = Files.writeString(dir.resolve("input"), GOOD);
        assertThrows(IOException.class, () -> PlinkScoreWeights.prepare(input, 2, markers, true, dir, warnings));
    }

    @Test void unresolvedPanelMarkerCannotBeTreatedAsAbsent() throws IOException {
        Path input = Files.writeString(dir.resolve("input"), GOOD + MISSING);
        var markers = new HashMap<>(PANEL);
        markers.put("missing", null);
        assertThrows(IOException.class, () -> PlinkScoreWeights.prepare(input, 2, markers, true, dir, warnings));
    }

    @Test void preserveExistingFile() throws IOException {
        Path prior = Files.writeString(dir.resolve("weights.tsv"), "prior");
        assertThrows(IOException.class, () -> prepare(GOOD, false));
        assertEquals("prior", Files.readString(prior));
    }

    @Test void truncatedGzipMustFail() throws IOException {
        Path path = dir.resolve("invalid.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(path))) {
            gz.write(GOOD.getBytes(StandardCharsets.UTF_8));
        }
        try (var channel = Files.newByteChannel(path, java.nio.file.StandardOpenOption.WRITE)) {
            channel.truncate(channel.size() - 4);
        }
        assertThrows(IOException.class, () -> PlinkScoreWeights.prepare(path, 2, PANEL, false, dir, warnings));
    }
}
