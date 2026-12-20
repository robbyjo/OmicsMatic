/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MagmaAssociationRunsTest {
    private static final String HEADER = "factor\tmode\ttest_direction\tenrichment_mode\tpath\n";
    private static final String RUN = "F2\tlinear_positive\tone-sided, positive\tLinear\tresult.tsv\n";
    private static final String COLUMNS = "Celltype\tTYPE\tOBS_GENES\tBETA\tBETA_STD\tSE\tP\tEnrichmentMode\tinput_level\n";
    private static final String LINEAR = "Bergmann glia\tCOVAR\t16681\t.0040\t+0.07\t.002\t3.2e-04\tLinear\t2\n";
    private static final String TOP = "Bergmann glia\tSET\t622\t-.02\t-.50\t0.005\t.97\tTop 10%\t2\n";

    @TempDir Path root;
    private final Map<String, String> hashes = new LinkedHashMap<>();
    private final List<List<String>> rows = new ArrayList<>();

    private void read(String manifest) throws IOException {
        Path file = Files.writeString(root.resolve("runs.tsv"), manifest);
        MagmaAssociationRuns.read(file, hashes, fields -> rows.add(List.of(fields)));
    }

    @Test void declaredModelCannotUseTheWrongEnrichmentMode() throws IOException {
        Files.writeString(root.resolve("result.tsv"), COLUMNS + TOP + LINEAR);
        var required = Map.of("marker_default", "Top 10%", "linear_positive", "Linear");
        for (String row : List.of(RUN.replace("linear_positive","marker_default"), RUN.replace("Linear","Top 10%"))) {
            Path file = Files.writeString(root.resolve("runs.tsv"), HEADER + row);
            IOException e = assertThrows(IOException.class, () ->
                    MagmaAssociationRuns.read(file, hashes, required, fields -> fail("Unexpected row")));
            assertTrue(e.getMessage().contains("enrichment_mode"));
        }
    }

    @Test void selectsEachModeInManifestOrderAndPreservesOriginalTokens() throws IOException {
        Path result = Files.writeString(root.resolve("result.tsv"), COLUMNS + TOP + LINEAR
                + TOP.replace("Bergmann glia", "Astrocyte").replace("622", "1254"));
        read(HEADER + "F2\tmarker_default\tpositive set\tTop 10%\t" + result.toAbsolutePath() + "\n" + RUN);
        assertEquals(List.of(
                List.of("F2", "marker_default", "Bergmann glia", "positive set", "622", "-.02", "-.50", "0.005", ".97"),
                List.of("F2", "marker_default", "Astrocyte", "positive set", "1254", "-.02", "-.50", "0.005", ".97"),
                List.of("F2", "linear_positive", "Bergmann glia", "one-sided, positive", "16681", ".0040", "+0.07", ".002", "3.2e-04")
        ), rows);
        String hash = FollowupSupport.hash(result);
        assertEquals(Map.of("run_1", hash, "run_2", hash), hashes);
    }

    @Test void acceptsSingleModeRunsWithExtraReorderedColumnsAndDistinctLocalLevel() throws IOException {
        Path first = Files.writeString(root.resolve("result.tsv"), COLUMNS + LINEAR);
        Path second = Files.writeString(root.resolve("other run.tsv"),
                "level\tP\tinput_level\tCelltype\tOBS_GENES\tTYPE\tSE\tEnrichmentMode\tBETA_STD\tBETA\tlog10p\n"
                + "1\t1E-05\t2\tBergmann glia\t15000\tCOVAR\t.005\tLinear\t.03\t.012\t5\n");
        read(HEADER + RUN + RUN.replace("F2", "F3").replace("result.tsv", "other run.tsv"));
        assertEquals(2, rows.size());
        assertEquals(List.of("F3", "linear_positive", "Bergmann glia", "one-sided, positive",
                "15000", ".012", ".03", ".005", "1E-05"), rows.get(1));
        assertEquals(Map.of("run_1", FollowupSupport.hash(first), "run_2", FollowupSupport.hash(second)), hashes);
    }

    @Test void topAloneIsValidAndMissingStatisticsArePassedToTheCommonValidator() throws IOException {
        Files.writeString(root.resolve("result.tsv"), COLUMNS + TOP.replace(".97", "NA"));
        read(HEADER + "F4\tmarkers\tpositive\tTop 10%\tresult.tsv\n");
        assertEquals("NA", rows.get(0).get(8));
    }

    @Test void rejectsBadManifestHeadersWidthsEmptyFieldsAndModeAliases() {
        for (String manifest : List.of("", HEADER, HEADER.replace("path", "Path") + RUN, HEADER + "\n",
                HEADER + RUN.replace("F2", ""), HEADER + RUN.replace("positive\tLinear", "positive\tlinear"),
                HEADER + RUN.replace("Linear", "top-decile"), HEADER + RUN.replace("result.tsv", ""),
                HEADER + RUN.replace("result.tsv", "result.tsv\textra"), HEADER + "F1\tmode\ttest\tLinear\n")) {
            IOException e = assertThrows(IOException.class, () -> read(manifest), manifest);
            assertFalse(e instanceof NoSuchFileException, manifest);
        }
    }

    @Test void refusesDuplicateFactorModeAndInconsistentPerModeSettings() throws IOException {
        Files.writeString(root.resolve("result.tsv"), COLUMNS + LINEAR + TOP);
        String another = RUN.replace("F2", "F3");
        for (String bad : List.of(RUN, another.replace("one-sided, positive", "two-sided"),
                another.replace("Linear", "Top 10%"))) {
            assertThrows(IOException.class, () -> read(HEADER + RUN + bad), bad);
        }
    }

    @Test void rejectsBadResultHeadersNonrectangularRowsAndAbsentSelection() throws IOException {
        for (String text : List.of("", COLUMNS, COLUMNS + TOP, COLUMNS.replace("OBS_GENES", "NGENES") + LINEAR,
                COLUMNS.replace("BETA_STD", "BETA") + LINEAR, COLUMNS + LINEAR.stripTrailing() + "\textra\n",
                COLUMNS + "x\tCOVAR\n", COLUMNS + LINEAR.replace("Linear", "linear"),
                COLUMNS + LINEAR.replace("COVAR", "SET"))) {
            Files.writeString(root.resolve("result.tsv"), text);
            assertThrows(IOException.class, () -> read(HEADER + RUN), text);
        }
    }

    @Test void rejectsRepeatedOrInvalidSelectedCellWithoutRepair() throws IOException {
        for (String cell : List.of("Bergmann glia", "", "NA", " padded", "padded ", "bad\u0007name")) {
            Files.writeString(root.resolve("result.tsv"), COLUMNS + LINEAR + LINEAR.replace("Bergmann glia", cell));
            assertThrows(IOException.class, () -> read(HEADER + RUN), cell);
        }
    }

    @Test void requiresOneCanonicalPositiveInputLevelAcrossRowsAndRuns() throws IOException {
        Path result = root.resolve("result.tsv");
        for (String bad : List.of("", "0", "-1", "02", "2.0", "2147483648")) {
            Files.writeString(result, COLUMNS + LINEAR.replace("\t2\n", "\t" + bad + "\n"));
            assertThrows(IOException.class, () -> read(HEADER + RUN), bad);
        }
        String other = LINEAR.replace("Bergmann glia", "Astrocyte").replace("\t2\n", "\t3\n");
        Files.writeString(result, COLUMNS + LINEAR + other);
        assertThrows(IOException.class, () -> read(HEADER + RUN));
        Files.writeString(result, COLUMNS + LINEAR);
        Files.writeString(root.resolve("second.tsv"), COLUMNS + other);
        assertThrows(IOException.class, () -> read(HEADER + RUN + RUN.replace("F2", "F3").replace("result", "second")));
    }

    @Test void missingManifestOrResultPreservesNoSuchFileException() {
        assertThrows(NoSuchFileException.class, () ->
                MagmaAssociationRuns.read(root.resolve("absent"), hashes, fields -> fail()));
        assertThrows(NoSuchFileException.class, () -> read(HEADER + RUN));
    }

    @Test void detectsInputChangeAndPropagatesSinkFailures() throws IOException {
        Path result = Files.writeString(root.resolve("result.tsv"), COLUMNS + LINEAR);
        Path runs = Files.writeString(root.resolve("runs.tsv"), HEADER + RUN);
        IOException rejected = new IOException("Rejected numeric field");
        assertSame(rejected, assertThrows(IOException.class, () ->
                MagmaAssociationRuns.read(runs, hashes, fields -> { throw rejected; })));
        IOException changed = assertThrows(IOException.class, () ->
                MagmaAssociationRuns.read(runs, hashes, fields -> Files.writeString(result,
                        COLUMNS + LINEAR.replace(".0040", ".0041"), StandardOpenOption.TRUNCATE_EXISTING)));
        assertTrue(changed.getMessage().contains("changed while reading"));
        assertTrue(hashes.isEmpty());
    }
}
