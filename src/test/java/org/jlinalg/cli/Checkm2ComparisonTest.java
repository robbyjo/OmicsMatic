/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;

class Checkm2ComparisonTest {
    @TempDir Path dir;
    private static final String HEADER = "bin\tCompleteness_CheckM2\tContamination_CheckM2\tTotal_Contigs\tGenome_Size"
            + "\tContig_N50\tMax_Contig_Length\n";
    private static final String A = "a\t91.2\t4.90\t12\t1000\t101\t220\n";
    private static final String B = "b\t90\t4.9\t12\t1000\t101\t220\n";
    private static final String EXTRA = "other\t98\t0.01\t12\t1000\t101\t220\n";
    private static final String OUTPUT = "Name\tbin\tobserved_completeness\tpublished_completeness"
            + "\tdelta_completeness\tobserved_contamination\tpublished_contamination\tdelta_contamination"
            + "\tobserved_strict_pair\tpublished_strict_pair\tassembly_statistics_match\n";
    private final List<String> warnings = new ArrayList<>();

    private static Checkm2Reports.Row row(String name, String completeness, String contamination) {
        return new Checkm2Reports.Row(name, new BigDecimal(completeness), new BigDecimal(contamination),
                "Gradient Boost (General Model)", 11, new BigDecimal("0.912"), 101L, new BigDecimal("222.50"),
                1000L, new BigDecimal("0.42"), 3L, 12L, 220L, "None");
    }

    private static Checkm2Reports.Row row(String name) {
        return row(name, "91.20", "4.9");
    }

    private String read(String file) throws IOException {
        return Files.readString(dir.resolve(file));
    }

    private void write(List<Checkm2Reports.Row> rows, String ref, String map) throws IOException {
        Path reference = Files.writeString(dir.resolve("published.tsv"), ref);
        Path mapping = map == null ? null : Files.writeString(dir.resolve("names.tsv"), map);
        Checkm2Comparison.write(dir, rows, reference, mapping, warnings);
    }

    private void reject(List<Checkm2Reports.Row> rows, String ref, String map) {
        assertThrows(IOException.class, () -> write(rows, ref, map));
        assertFalse(Files.exists(dir.resolve("comparison.tsv")));
        assertFalse(Files.exists(dir.resolve("reference-summary.tsv")));
    }

    @Test void mapsByExactNameInReportOrderAndCountsEveryReferenceBin() throws IOException {
        String reference = HEADER + A + B.replace("\t12\t", "\t13\t") + EXTRA;
        var rows = List.of(row("y.1", "91.01", "2.0"), row("x.2"));
        write(rows, reference, "Name\tbin\nx.2\ta\ny.1\tb\n");
        assertEquals(OUTPUT + "y.1\tb\t91.01\t90\t1.01\t2.0\t4.9\t-2.9\ttrue\tfalse\tfalse\n"
                + "x.2\ta\t91.20\t91.2\t0.00\t4.9\t4.90\t0.00\ttrue\ttrue\ttrue\n", read("comparison.tsv"));
        assertEquals("metric\tvalue\nreference_bins\t3\nreference_strict_pair\t2\nmatched_bins\t2\nsame_scores\t1\n"
                + "same_assembly_statistics\t1\nchanged_strict_pair\t1\n", read("reference-summary.tsv"));
        assertEquals(3, warnings.size());
        assertTrue(warnings.stream().allMatch(w -> w.startsWith("WARNING.")));
    }

    @Test void matchesDirectlyAcrossReorderedAuthorColumnsAndIgnoresCheckM1() throws IOException {
        String body = "bin\tCompleteness_CheckM1\tContamination_CheckM1\tCompleteness_CheckM2\tContamination_CheckM2"
                + "\tContig_N50\tGenome_Size\tTotal_Contigs\tMax_Contig_Length\tgtdb_ani\n"
                + "sample\t34.1\t2.2\t91.2\t4.90\t101\t1000\t12\t220\tN/A\n";
        write(List.of(row("sample")), body, null);
        assertEquals(OUTPUT + "sample\tsample\t91.20\t91.2\t0.00\t4.9\t4.90\t0.00\ttrue\ttrue\ttrue\n",
                read("comparison.tsv"));
        assertTrue(warnings.isEmpty());
        assertThrows(IOException.class, () -> write(List.of(row("sample")), body, null));
    }

    @Test void handlesGzipCrLfAndQuotedIdentifiers() throws IOException {
        Path reference = dir.resolve("published.tsv.gz");
        Path mapping = dir.resolve("ids.tsv.gz");
        try (var r = new GZIPOutputStream(Files.newOutputStream(reference));
             var m = new GZIPOutputStream(Files.newOutputStream(mapping))) {
            r.write((HEADER + A.replace("a\t", "\"lib \"\"A\"\"\"\t")).replace("\n", "\r\n").getBytes(UTF_8));
            m.write("Name\tbin\r\n\"id \"\"B\"\"\"\t\"lib \"\"A\"\"\"\r\n".getBytes(UTF_8));
        }
        Checkm2Comparison.write(dir, List.of(row("id \"B\"")), reference, mapping, warnings);
        assertTrue(read("comparison.tsv").startsWith(OUTPUT + "\"id \"\"B\"\"\"\t\"lib \"\"A\"\"\"\t"));
        assertTrue(warnings.isEmpty());
    }

    @Test void comparesExactDecimalsWithStrictBoundsAndUncappedContamination() throws IOException {
        String ref = HEADER + A.replace("4.90", "5") + B.replace("4.9", "102.25")
                + EXTRA.replace("98", "90.0000000000000001").replace("0.01", "4.9999999999999999");
        write(List.of(row("a", "91.20", "4.9999999999999999"), row("b", "90", "102.25"),
                row("other", "90", "5")), ref, null);
        List<String> lines = Files.readAllLines(dir.resolve("comparison.tsv"));
        String[] a = lines.get(1).split("\t");
        assertEquals(new BigDecimal("-0.0000000000000001"), new BigDecimal(a[7]));
        assertTrue(lines.get(1).endsWith("\ttrue\tfalse\ttrue"));
        assertTrue(lines.get(2).endsWith("\tfalse\tfalse\ttrue"));
        assertTrue(lines.get(3).endsWith("\tfalse\ttrue\ttrue"));
        assertEquals(new BigDecimal("-0.0000000000000001"), new BigDecimal(lines.get(3).split("\t")[4]));
        assertTrue(read("reference-summary.tsv").contains("reference_strict_pair\t1\n"));
        assertTrue(read("reference-summary.tsv").contains("changed_strict_pair\t2\n"));
    }

    @ParameterizedTest @ValueSource(strings = {"12", "1000", "101", "220"})
    void checksEachAssemblyStatisticEvenWhenBothScoresMatch(String field) throws IOException {
        String changed = A.replace("\t" + field, "\t" + (Integer.parseInt(field) + 1));
        write(List.of(row("a")), HEADER + changed, null);
        assertTrue(read("comparison.tsv").endsWith("\ttrue\ttrue\tfalse\n"));
        assertTrue(read("reference-summary.tsv").contains("same_scores\t1\nsame_assembly_statistics\t0\n"));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("Assembly statistics"));
    }

    @Test void requiresAUniqueExactReportMatch() {
        for (var bad : List.of(List.<Checkm2Reports.Row>of(), List.of(row("a"), row("a")), List.of(row("A")),
                List.of(row("a ")), List.of(row("a"), row("absent")))) {
            reject(bad, HEADER + A + B, null);
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "Name\tbin\n", "bin\tName\na\tx\nb\ty", "Name\tbin\textra\nx\ta\t1\ny\tb\t1",
            "Name\tbin\nx\ta", "Name\tbin\nx\ta\ny\tb\nz\tother", "Name\tbin\nx\ta\nx\tb\ny\tb",
            "Name\tbin\nx\ta\ny\ta", "Name\tbin\nx\ta\ny\tnot-present", "Name\tbin\nx\ta\ny\t",
            "Name\tbin\nx\ta\ny", "Name\tbin\nx\ta\ny\tb\textra", "Name\tbin\nx\ta\ny\t\"a\"",
            "Name\tbin\nx\ta\nY\tb", "Name\tbin\nx\ta\ny\t\"b", "Name\tbin\nx\ta\ny\tb\u0001"})
    void rejectsIncompleteAmbiguousOrMalformedMappings(String mapping) {
        reject(List.of(row("x"), row("y")), HEADER + A + B + EXTRA, mapping);
    }

    @Test void requiresCompleteReferenceAndUniqueColumns() {
        for (String ref : List.of("", HEADER, HEADER + "\n", HEADER.replace("bin", "ID") + A,
                HEADER.replace("CheckM2", "CheckM1") + A, HEADER + A + B + B,
                HEADER + A + B.replace("b\t", "\"a\"\t"), HEADER + A.strip() + "\textra\n",
                HEADER + A + "truncated", "bin\t" + HEADER + "a\t" + A, "x\tx\t" + HEADER + "1\t2\t" + A,
                "\t" + HEADER + "\t" + A, HEADER.replace("Total_Contigs", "missing") + A)) {
            reject(List.of(row("a")), ref, null);
        }
    }

    static Stream<Arguments> invalid() {
        return Stream.of(Arguments.of(0, ""), Arguments.of(0, " "), Arguments.of(0, "\"\""),
                Arguments.of(0, "k\u0001"), Arguments.of(0, "k\""), Arguments.of(1, "N/A"), Arguments.of(1, "100.01"),
                Arguments.of(1, "NaN"), Arguments.of(1, "-0.1"), Arguments.of(2, "-0.1"), Arguments.of(2, "Inf"),
                Arguments.of(2, " 5"), Arguments.of(3, "1001"), Arguments.of(3, "1.0"), Arguments.of(4, "0"),
                Arguments.of(4, "99999999999999999999"), Arguments.of(5, "221"), Arguments.of(6, "1001"));
    }

    @ParameterizedTest @MethodSource("invalid")
    void validatesEvenUnmatchedReferenceBins(int index, String value) {
        String[] bad = EXTRA.strip().split("\t", -1);
        bad[index] = value;
        var ex = assertThrows(IOException.class, () -> write(List.of(row("a")), HEADER + A + String.join("\t", bad), null));
        assertTrue(ex.getMessage().contains("line 3"));
        assertFalse(Files.exists(dir.resolve("comparison.tsv")));
    }
}
