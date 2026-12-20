/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;

class SylphProfilesTest {
    @TempDir Path dir;
    private static final String HEADER = "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\t"
            + "Adjusted_ANI\tEff_cov\tANI_5-95_percentile\tEff_lambda\tLambda_5-95_percentile\tMedian_cov\t"
            + "Mean_cov_geq1\tContainment_ind\tNaive_ANI\tkmers_reassigned\tContig_name\n";
    private static final String ABUNDANCE = "sample_file\tgenome_file\ttaxonomic_abundance\tsequence_abundance\n";
    private static final String SAMPLES = "sample_file\tgenomes\tstatus\n";
    private static final String A = "atlas A";
    private static final String B = "/other folder/atlas A";

    private static String row(String sample, String genome, String tax, String seq) {
        return String.join("\t", sample, genome, tax, seq, "99.80", "1.015", "98.78-101.22", "1.015",
                "0.95-1.08", "2", "1.910", "71/100", "98.90", "3", "") + "\n";
    }

    private static String one() {
        return row(A, "database/g", "100.0000", "100.0000");
    }

    private long check(String input, Map<String, Integer> expected) throws IOException {
        return SylphProfiles.validate(Files.writeString(dir.resolve("raw.tsv"), input), expected, dir);
    }

    @Test void preservesPathLabelsRawOrderAndPrecisionWhileReportingAllSamplesInDesignOrder() throws IOException {
        var expected = new LinkedHashMap<String, Integer>();
        expected.put(A, 2);
        expected.put("empty", 0);
        expected.put(B, 1);
        String raw = HEADER + row(B, "database/g", "100.0000", "100.0000")
                + row(A, "database/g", "60.5000", "30.0001")
                + row(A, "other database/g", "39.5000", "69.9999");
        assertEquals(3L, check(raw.replace("\n", "\r\n"), expected));
        assertEquals(ABUNDANCE + B + "\tdatabase/g\t100.0000\t100.0000\n"
                + A + "\tdatabase/g\t60.5000\t30.0001\n"
                + A + "\tother database/g\t39.5000\t69.9999\n", Files.readString(dir.resolve("abundance.tsv")));
        assertEquals(SAMPLES + A + "\t2\tcompleted\nempty\t0\tNO_RESULT\n" + B + "\t1\tcompleted\n",
                Files.readString(dir.resolve("samples.tsv")));
    }

    @Test void emptyFileWithNoDetectionsKeepsSampleRowsAndNoInventedGenome() throws IOException {
        assertEquals(0L, check("", Map.of(A, 0)));
        assertEquals(ABUNDANCE, Files.readString(dir.resolve("abundance.tsv")));
        assertEquals(SAMPLES + A + "\t0\tNO_RESULT\n", Files.readString(dir.resolve("samples.tsv")));
    }

    @ParameterizedTest @ValueSource(strings = {"LOW", "HIGH"})
    void acceptsMissingIntervalsAndUpstreamCoverageFlags(String flag) throws IOException {
        String entry = one().replace("98.78-101.22\t1.015\t0.95-1.08", "NA-NA\t" + flag + "\tNA-NA")
                .replace("\t\n", "\tpart 1\n");
        assertEquals(1L, check(HEADER + entry, Map.of(A, 1)));
    }

    @Test void bothRoundedSumsMayDifferFromOneHundred() throws IOException {
        String raw = HEADER + row(A, "a", "33.3333", "33.3334")
                + row(A, "b", "33.3333", "33.3334") + row(A, "c", "33.3333", "33.3333");
        assertEquals(3L, check(raw, Map.of(A, 3)));
    }

    @Test void retainsZeroAtPrintedPrecision() throws IOException {
        String raw = HEADER + one() + row(A, "small", "0.0000", "0.0000");
        assertEquals(2L, check(raw, Map.of(A, 2)));
        assertTrue(Files.readString(dir.resolve("abundance.tsv")).endsWith("small\t0.0000\t0.0000\n"));
    }

    static Stream<Arguments> invalidReports() {
        Map<String, Integer> positive = Map.of(A, 1);
        String top = row(A, "first", "60.0000", "50.0000");
        return Stream.of(
                Arguments.of("", positive),
                Arguments.of(HEADER, positive),
                Arguments.of(HEADER, Map.of(A, 0)),
                Arguments.of(HEADER + one(), Map.of(A, 0)),
                Arguments.of(HEADER + one(), Map.of(A, 2)),
                Arguments.of(HEADER + one(), Map.of(A, 1, B, 1)),
                Arguments.of(HEADER + one(), Map.of(B, 1)),
                Arguments.of("", Map.of(A, -1)),
                Arguments.of("", Map.of("a\tb", 0)),
                Arguments.of(HEADER.replace("Eff_cov", "True_cov") + one(), positive),
                Arguments.of(HEADER + one().stripTrailing() + "\n", positive),
                Arguments.of(HEADER + one().replace("\n", "\tmore\n"), positive),
                Arguments.of(HEADER + one() + "\n", positive),
                Arguments.of(HEADER + top + row(A, "first", "40.0000", "50.0000"), Map.of(A, 2)),
                Arguments.of(HEADER + row(A, "last", "40.0000", "50.0000") + top, Map.of(A, 2)),
                Arguments.of(HEADER + top + row(A, "last", "40.0002", "50.0000"), Map.of(A, 2)),
                Arguments.of(HEADER + top + row(A, "last", "40.0000", "49.9998"), Map.of(A, 2)),
                Arguments.of(HEADER + one() + one().replace(A, B) + one(), Map.of(A, 1, B, 1)));
    }

    @ParameterizedTest @MethodSource("invalidReports")
    void rejectsInconsistentReports(String body, Map<String, Integer> expected) {
        assertThrows(IOException.class, () -> check(body, expected));
    }

    static Stream<Arguments> invalidValues() {
        return Stream.of(Arguments.of(1, " "), Arguments.of(1, "x\u0000y"), Arguments.of(2, "99.9999"),
                Arguments.of(2, "NaN"), Arguments.of(2, "100"), Arguments.of(2, "100.0001"),
                Arguments.of(3, "Infinity"), Arguments.of(3, "-1.0000"), Arguments.of(3, "100.00000"),
                Arguments.of(4, "100.01"), Arguments.of(5, "1e9"), Arguments.of(5, "9".repeat(320) + ".000"),
                Arguments.of(6, "90.00-89.99"), Arguments.of(6, "NA-90.00"), Arguments.of(7, "low"),
                Arguments.of(7, "NaN"), Arguments.of(8, "NaN-3.30"), Arguments.of(9, "0"),
                Arguments.of(10, "-3.100"), Arguments.of(11, "0/1"), Arguments.of(11, "4/3"),
                Arguments.of(11, "1/0"), Arguments.of(11, "1/2/3"), Arguments.of(12, "101.00"),
                Arguments.of(13, "30"), Arguments.of(13, "999999999999999999999"), Arguments.of(14, "\ufffd"));
    }

    @ParameterizedTest @MethodSource("invalidValues")
    void rejectsMalformedProfileFields(int column, String value) {
        String[] fields = one().split("\t", -1);
        fields[column] = value;
        assertThrows(IOException.class, () -> check(HEADER + String.join("\t", fields), Map.of(A, 1)));
    }

    @Test void neverOverwritesAnExistingProjection() throws IOException {
        Path output = Files.writeString(dir.resolve("abundance.tsv"), "prior");
        assertThrows(IOException.class, () -> check(HEADER + one(), Map.of(A, 1)));
        assertEquals("prior", Files.readString(output));
    }
}
