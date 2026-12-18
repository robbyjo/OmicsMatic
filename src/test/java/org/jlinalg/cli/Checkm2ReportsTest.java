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

class Checkm2ReportsTest {
    @TempDir Path dir;
    private static final String HEADER = "Name\tCompleteness\tContamination\tCompleteness_Model_Used\t"
            + "Translation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\t"
            + "GC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes";
    private static final String GENERAL = "Gradient Boost (General Model)";
    private static final String SPECIFIC = "Neural Network (Specific Model)";
    private static final String LOW = "Low confidence prediction - substantial (25%) disagreement between completeness prediction models";
    private static final String A = "z.1\t90.01\t4.99\t" + SPECIFIC
            + "\t11\t0.895\t2345\t301.12345678901234\t1024000\t0.47\t1001\t600\t20945\tNone";
    private static final String B = "a.2\t78.0\t103.25\t" + GENERAL
            + "\t4\t0.80\t4700\t322.0\t3410000\t0.50\t4000\t1010\t50522\t" + LOW;
    private final List<String> warnings = new ArrayList<>();

    private List<Checkm2Reports.Row> parse(String body) throws IOException {
        return Checkm2Reports.parse(Files.writeString(dir.resolve("input.tsv"), body), warnings);
    }

    private static String replace(int column, String value) {
        String[] f = A.split("\t", -1);
        f[column] = value;
        return String.join("\t", f);
    }

    @Test void preservesAllFieldsInInputOrderAndCountsWarnings() throws IOException {
        var rows = parse(HEADER + "\n" + A + "\n" + B + "\n");
        assertEquals(2, rows.size());
        assertEquals(new Checkm2Reports.Row("z.1", new BigDecimal("90.01"), new BigDecimal("4.99"),
                SPECIFIC, 11, new BigDecimal("0.895"), 2345L, new BigDecimal("301.12345678901234"),
                1024000L, new BigDecimal("0.47"), 1001L, 600L, 20945L, "None"), rows.get(0));
        assertEquals(new BigDecimal("103.25"), rows.get(1).contamination());
        assertEquals(LOW, rows.get(1).notes());
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("Additional_Notes"));
        Checkm2Reports.write(dir, rows);
        assertEquals(HEADER + "\tstrict_pair\n" + A + "\ttrue\n" + B + "\tfalse\n",
                Files.readString(dir.resolve("quality.tsv")));
        assertEquals("metric\tvalue\nbins\t2\nstrict_pair\t1\nlow_confidence\t1\ngeneral_model\t1\nspecific_model\t1\n",
                Files.readString(dir.resolve("summary.tsv")));
        assertThrows(IOException.class, () -> Checkm2Reports.write(dir, rows));
    }

    @Test void roundsNeitherReportedThresholdNorAverage() throws IOException {
        var row = parse(HEADER + "\n" + A.replace("90.01", "90.0000000000000001")
                .replace("4.99", "4.99999999999999999")).get(0);
        assertTrue(row.strictPair());
        assertEquals("301.12345678901234", row.averageGeneLength().toString());
        assertTrue(warnings.isEmpty());
    }

    @Test void acceptsGzipCrLfAndQuotedNames() throws IOException {
        Path file = dir.resolve("report.tsv.gz");
        String first = replace(0, "\"sample \"\"one\"\"\"");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write((HEADER + "\r\n" + first + "\r\n").getBytes(UTF_8));
        }
        var rows = Checkm2Reports.parse(file, warnings);
        assertEquals("sample \"one\"", rows.get(0).name());
        Checkm2Reports.write(dir, rows);
        assertEquals(first + "\ttrue", Files.readAllLines(dir.resolve("quality.tsv")).get(1));
    }

    @Test void distinguishesIdentifiersAndRetainsLargeSizes() throws IOException {
        var rows = parse(HEADER + "\n" + A + "\n" + A.replace("z.1", "Z.1").replace("1024000", "5500000000"));
        assertEquals(List.of("z.1", "Z.1"), rows.stream().map(Checkm2Reports.Row::name).toList());
        assertEquals(5500000000L, rows.get(1).genomeSize());
    }

    @Test void lowConfidenceDoesNotRemovePredictionsFromTheNumericalComparison() throws IOException {
        var rows = parse(HEADER + "\n" + replace(13, LOW.replace("25%", "100%")));
        Checkm2Reports.write(dir, rows);
        assertTrue(rows.get(0).strictPair());
        assertTrue(Files.readString(dir.resolve("summary.tsv")).contains("strict_pair\t1\nlow_confidence\t1\n"));
    }

    static Stream<Arguments> boundaries() {
        return Stream.of(Arguments.of("90.00", "4.99", false, true), Arguments.of("90.01", "5.0", false, true),
                Arguments.of("90", "5", false, true), Arguments.of("0.0", "0.0", false, false),
                Arguments.of("100.0", "0.0", true, false), Arguments.of("99.0", "5.01", false, false),
                Arguments.of("89.99", "1.00", false, false));
    }

    @ParameterizedTest @MethodSource("boundaries")
    void strictPairUsesBothExclusiveCutoffs(String c, String t, boolean result, boolean boundary) throws IOException {
        var row = parse(HEADER + "\n" + A.replace("90.01", c).replace("4.99", t)).get(0);
        assertEquals(result, row.strictPair());
        assertEquals(boundary, warnings.stream().anyMatch(s -> s.contains("equality")));
    }

    @ParameterizedTest @ValueSource(strings = {"", "Name", "Name\tCompleteness\tContamination", "other"})
    void rejectsMissingOrIncompleteHeader(String header) {
        assertThrows(IOException.class, () -> parse(header + "\n" + A));
    }

    @Test void rejectsNondefaultHeadersAndEmptyResults() {
        for (String text : List.of("", HEADER + "\n", HEADER + "\n\n", HEADER + "\n" + A + "\n\n",
                HEADER.replace("Completeness\t", "Completeness_General\t") + "\n" + A,
                HEADER.replace("Additional_Notes", "Cosine_Similarity\tAdditional_Notes") + "\n" + A,
                HEADER.replace("Contig_N50\tAverage_Gene_Length", "Average_Gene_Length\tContig_N50") + "\n" + A,
                HEADER + "\n" + A + "\textra", HEADER + "\n" + A.substring(0, A.lastIndexOf('\t')))) {
            assertThrows(IOException.class, () -> parse(text));
        }
    }

    @ParameterizedTest @ValueSource(strings = {"z.1", "\"z.1\""})
    void rejectsDuplicateNames(String duplicate) {
        var ex = assertThrows(IOException.class, () -> parse(HEADER + "\n" + A + "\n" + replace(0, duplicate)));
        assertTrue(ex.getMessage().contains("line 3"));
        assertTrue(ex.getMessage().contains("Duplicate"));
    }

    static Stream<Arguments> invalid() {
        return Stream.of(Arguments.of(0, ""), Arguments.of(0, " "), Arguments.of(0, "\"\""),
                Arguments.of(0, "\"unclosed"), Arguments.of(0, "X\u0001Y"), Arguments.of(0, "X\u007fY"),
                Arguments.of(0, "X\ufffdY"), Arguments.of(1, "NaN"), Arguments.of(1, "-0.01"),
                Arguments.of(1, "100.01"), Arguments.of(1, " 97"), Arguments.of(2, "-1"), Arguments.of(2, "Inf"),
                Arguments.of(2, "1e9999"), Arguments.of(3, "General"), Arguments.of(4, "0"),
                Arguments.of(4, "32"), Arguments.of(4, "4294967307"), Arguments.of(5, "1.01"),
                Arguments.of(5, "-0.1"), Arguments.of(6, "20946"), Arguments.of(6, "2345.0"),
                Arguments.of(7, "0.0"), Arguments.of(7, "Infinity"), Arguments.of(8, "100"),
                Arguments.of(8, "9223372036854775808"), Arguments.of(9, "47.0"), Arguments.of(9, "-0.1"),
                Arguments.of(10, "0"), Arguments.of(11, "1024001"), Arguments.of(12, "0"),
                Arguments.of(13, ""), Arguments.of(13, LOW.replace("25%", "24%")), Arguments.of(13, "unknown"));
    }

    @ParameterizedTest @MethodSource("invalid")
    void rejectsInvalidFieldWithLineNumber(int column, String value) {
        var error = assertThrows(IOException.class, () -> parse(HEADER + "\n" + replace(column, value)));
        assertTrue(error.getMessage().contains("line 2"), error.getMessage());
    }
}
