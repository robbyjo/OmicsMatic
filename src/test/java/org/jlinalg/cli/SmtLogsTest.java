/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SmtLogsTest {
    @TempDir Path tmp;
    private final List<String> warnings = new ArrayList<>();
    private static final String HEADER = """
            Summary of Genetic Correlation Results
               p1   p2   rg se z p h2_obs h2_obs_se h2_int h2_int_se gcov_int gcov_int_se
            """;
    private static final String A = """
            Reading summary statistics from A.sumstats.gz ...
            Total Observed scale h2: 0.10 (0.02)
            """;
    private static final String B = """
            Reading summary statistics from B.sumstats.gz ...
            Total Observed scale h2: 0.20 (0.04)
            """;
    private static final String CROSS = "A.sumstats.gz B.sumstats.gz -0.2500 0.05 -5 5.7e-07 0.2 0.04 1 0.02 -0.02 0.03\n";

    private void extract(String first, String second) throws IOException {
        var logs = List.of(Files.writeString(tmp.resolve("A.log"), first), Files.writeString(tmp.resolve("B.log"), second));
        SmtLogs.extract(logs, List.of("A", "B"), tmp, warnings);
    }

    @Test void readsBothPathStylesAndRetainsDisplayedCorrelationFields() throws IOException {
        String windows = "C:\\LD scores\\B.sumstats.gz", unix = "/data/project A/A.sumstats.gz";
        String first = (B + B + A + HEADER
                + "B.sumstats.gz B.sumstats.gz 1.0 0 inf 0 0.2 0.04 1 0.02 1 0.02\n"
                + "B.sumstats.gz A.sumstats.gz -0.2500 5.00e-02 -5 5.7e-07 0.1 0.02 1 0.02 -0.02 0.03\n"
                + "\nAnalysis finished at 12:00\nTotal time elapsed: 3.0s\n")
                .replace("B.sumstats.gz", windows).replace("A.sumstats.gz", unix).replace("\n", "\r\n");
        var logs = List.of(Files.writeString(tmp.resolve("one.log"), first),
                Files.writeString(tmp.resolve("two.log"), A + A + HEADER
                        + "A.sumstats.gz A.sumstats.gz 1 0.0001 10000 0 0.1 0.02 1 0.02 1 0.02\n"));
        SmtLogs.extract(logs, List.of("B", "A"), tmp, warnings);
        assertEquals("A\t0.1\t0.02\nB\t0.2\t0.04\n", Files.readString(tmp.resolve("ldsc_h2s.txt")));
        assertEquals("B\tA\t-0.2500\t5.00e-02\t5.7e-07\n", Files.readString(tmp.resolve("ldsc_rgs.txt")));
        assertTrue(warnings.isEmpty());
        assertFalse(Files.exists(tmp.resolve("ldsc_ns.txt")));
    }

    @Test void groupsByFirstTraitAndSelectsUpperMiddleWithItsOriginalSe() throws IOException {
        extract(A + """
                Total Observed scale h2: 0.50 (0.012)
                Reading summary statistics from B.sumstats.gz ...
                Total Observed scale h2: 0.30 (0.000012)
                Total Observed scale h2: 0.15 (0.7)
                """ + HEADER + CROSS, B);
        assertEquals("A\t0.3\t1.2e-05\nB\t0.2\t0.04\n", Files.readString(tmp.resolve("ldsc_h2s.txt")));
        assertTrue(warnings.isEmpty());
    }

    @Test void missingRgRemainsEmptyAndNegativeH2IsRetained() throws IOException {
        extract(A + HEADER + "A.sumstats.gz B.sumstats.gz NA NA NA NA -0.2 0.04 1 0.02 0 0.02\n",
                B.replace("0.20", "-0.20"));
        assertEquals("A\t0.1\t0.02\nB\t-0.2\t0.04\n", Files.readString(tmp.resolve("ldsc_h2s.txt")));
        assertEquals(0, Files.size(tmp.resolve("ldsc_rgs.txt")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Missing rG")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Nonpositive")));
    }

    @Test void noCorrelationTableWarnsWithoutFillingInEstimates() throws IOException {
        extract(A, B);
        assertEquals(0, Files.size(tmp.resolve("ldsc_rgs.txt")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("1 of 1")));
    }

    @Test void rejectsUnidentifiableTraitsAndInvalidHeritabilities() {
        for (String invalid : List.of(B, A.substring(A.indexOf("Total")), A.substring(0, A.indexOf("Total")),
                A.replace("0.10", "NaN"), A.replace("0.02", "-0.02"), A.replace("Observed", "Liability")))
            assertThrows(IOException.class, () -> extract(invalid, B), invalid);
        assertFalse(Files.exists(tmp.resolve("ldsc_h2s.txt")));
        assertFalse(Files.exists(tmp.resolve("ldsc_rgs.txt")));
    }

    @Test void rejectsDuplicateUnknownOrMalformedPairsBeforePublishingEitherFile() {
        for (String bad : List.of(CROSS + CROSS, CROSS.replace("B.sumstats", "C.sumstats"),
                CROSS.replace("A.sumstats", "B.sumstats"), CROSS.replace("0.05", "-0.05"),
                CROSS.replace("5.7e-07", "1.01"), CROSS.replace("-0.2500", "NaN"),
                CROSS.replace("-0.2500", "NA"), CROSS.replace("0.03", ""), HEADER + CROSS))
            assertThrows(IOException.class, () -> extract(A + HEADER + bad, B), bad);
        assertThrows(IOException.class, () -> extract(A + HEADER + CROSS, B + HEADER
                + CROSS.replace("A.sumstats.gz B.sumstats.gz", "B.sumstats.gz A.sumstats.gz")));
        assertThrows(IOException.class, () -> extract(A + CROSS, B));
        assertFalse(Files.exists(tmp.resolve("ldsc_h2s.txt")));
        assertFalse(Files.exists(tmp.resolve("ldsc_rgs.txt")));
    }

    @Test void missingFileIsUnavailableAndRepeatedTraitNamesFail() {
        var logs = List.of(tmp.resolve("A.log"), tmp.resolve("B.log"));
        assertThrows(VariantScoreAnalysis.Unavailable.class,
                () -> SmtLogs.extract(logs, List.of("A", "B"), tmp, warnings));
        assertThrows(IOException.class, () -> SmtLogs.extract(logs, List.of("A", "A"), tmp, warnings));
        assertThrows(IOException.class, () -> SmtLogs.extract(logs, List.of("A"), tmp, warnings));
    }
}
