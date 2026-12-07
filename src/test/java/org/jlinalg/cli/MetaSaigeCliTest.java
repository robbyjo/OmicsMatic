/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MetaSaigeCliTest {
    @TempDir Path temp;
    private static final String MASK = "7\tGCK\tlof_0.01\t0.1\t4.5\t2\t1\tNA";
    private static final String SECOND = "7\tGCK\tlof_0.001\t0.2\t2\t1\t1\t0.2";
    private static final String COMBINED = "7\tGCK\tCauchy\t0.133\tNA\tNA\tNA\tNA";

    private Path original(String... rows) throws IOException {
        Files.writeString(temp.resolve("requested-genes.txt"), "GCK\n");
        Files.writeString(temp.resolve("requested-masks.txt"), "lof_0.01\nlof_0.001\n");
        return Files.writeString(temp.resolve("upstream-results.tsv"), MetaSaigeResults.HEADER + "\r\n" + String.join("\r\n", rows) + "\r\n");
    }

    @Test void completeResultsPreserveExactOriginalBytes() throws Exception {
        byte[] expected = Files.readAllBytes(original(MASK, SECOND, COMBINED));
        var summary = new LinkedHashMap<String,Object>();
        MetaSaigeResults.inspect(temp, "7", summary, new ArrayList<>());
        assertArrayEquals(expected, Files.readAllBytes(temp.resolve("results.tsv")));
        assertEquals(2L, summary.get("reportable_mask_rows"));
        assertEquals(1, summary.get("genes_with_complete_tests"));
    }

    @Test void partialResultsPreserveOriginalAndWithholdUnsupportedCombinations() throws Exception {
        Path upstream = original(MASK, SECOND.replace("\t0.2\t2", "\tNA\t2"), COMBINED);
        Files.writeString(temp.resolve("requested-genes.txt"), "GCK\nOTHER\n");
        var warnings = new ArrayList<String>();
        MetaSaigeResults.inspect(temp, "7", new LinkedHashMap<>(), warnings);
        assertTrue(Files.readString(upstream).contains(COMBINED));
        assertEquals(List.of(MetaSaigeResults.HEADER, MASK), Files.readAllLines(temp.resolve("results.tsv")));
        assertTrue(Files.readString(temp.resolve("mask-coverage.tsv")).contains("OTHER\t2\t0\tfalse"));
        assertEquals(1, warnings.size());
    }

    @Test void cachedCauchyWithoutAnyComputedMaskIsARecordedFailure() throws Exception {
        Path upstream = original("7\tGCK\tCauchy\t0.5\tNA\tNA\tNA\tNA");
        assertTrue(assertThrows(IOException.class, () -> MetaSaigeResults.inspect(temp, "7", new LinkedHashMap<>(), new ArrayList<>())).getMessage().contains("No requested mask"));
        assertTrue(Files.isRegularFile(upstream));
        assertFalse(Files.exists(temp.resolve("results.tsv")));
    }

    @Test void rejectsMalformedResultCoordinateAndDuplicateRows() throws Exception {
        for (String bad : List.of(MASK.replace("7\t", "8\t"), MASK.replace("GCK", "NOT_REQUESTED"), MASK)) {
            original(MASK, bad, COMBINED);
            assertThrows(IOException.class, () -> MetaSaigeResults.inspect(temp, "7", new LinkedHashMap<>(), new ArrayList<>()));
        }
    }

    @Test void cohortOrderRelativePrefixesAndOptionalAncestryArePreserved() throws Exception {
        Path one = Files.createDirectories(temp.resolve("cohort one"));
        Files.writeString(one.resolve("gwas.txt"), "GWAS");
        Files.writeString(one.resolve("markers.txt"), "Markers");
        Path manifest = temp.resolve("cohorts-input.tsv");
        Files.writeString(manifest, MetaSaigeInputs.HEADER + "\tancestry\ncohort one/gwas.txt\tcohort one/markers.txt\tcohort one/\t2\n");
        var evidence = new LinkedHashMap<String,Object>();
        assertEquals(1, MetaSaigeInputs.prepareCohorts(manifest, temp, evidence, new ArrayList<>()));
        String[] row = Files.readAllLines(temp.resolve("cohorts.tsv")).get(1).split("\t");
        assertEquals(one.resolve("GCK.txt"), Path.of(row[2] + "GCK.txt"));
        assertEquals("2", row[3]);
        assertEquals(FollowupSupport.hash(manifest), evidence.get("cohort_manifest_sha256"));
        Files.writeString(manifest, MetaSaigeInputs.HEADER + "\ngone\tcohort one/markers.txt\tcohort one/\n");
        assertThrows(NoSuchFileException.class, () -> MetaSaigeInputs.prepareCohorts(manifest, temp, evidence, new ArrayList<>()));
    }

    @Test void helpAndFailureStatusesWorkThroughMainEntryPoint() throws Exception {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"meta-saige", "--help"}, stream, stream));
            assertTrue(bytes.toString().contains("--r-library"));
            for (String trait : List.of("continuous", "unknown")) {
                Path out = temp.resolve(trait);
                String[] args = {"meta-saige", "run", "--cohorts", temp.resolve("absent.tsv").toString(),
                        "--chr", "7", "--trait", trait, "--out", out.toString()};
                assertEquals(trait.equals("continuous") ? 3 : 2, JLinAlgCli.run(args, stream, stream));
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("retry with a new --out"));
                assertFalse(Files.exists(out.resolve("results.tsv")));
                assertEquals(2, JLinAlgCli.run(args, stream, stream));
            }
        }
    }
}
