/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import io.jhdf.HdfFile;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PandasAtlasTest {
    @TempDir Path root;
    private final Map<String, Object> meta = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private Path input(Object samples, Object ages, Object broad, Object fine) throws IOException {
        Path file = Files.createTempDirectory(root, "source").resolve("atlas.h5ad");
        try (var hdf = HdfFile.write(file)) {
            var obs = hdf.putGroup("obs");
            var sample = obs.putGroup("sampleID");
            sample.putDataset("categories", new String[]{"S2", "S1", "unused"});
            sample.putDataset("codes", samples);
            var age = obs.putGroup("age_unified");
            age.putDataset("categories", new String[]{"18-34", "55-74", "14-20_second_trimester",
                    "23-31_preterm", "6-13_first_trimester"});
            age.putDataset("codes", ages);
            var one = obs.putGroup("level_1_annot");
            one.putDataset("categories", new String[]{"B and B plasma", "Neural"});
            one.putDataset("codes", broad);
            var two = obs.putGroup("level_2_annot");
            two.putDataset("categories", new String[]{"X/Y", "unseen"});
            two.putDataset("codes", fine);
        }
        return file;
    }

    private void calculate(Path file, Map<String, String> options) throws Exception {
        var opts = new HashMap<>(options);
        opts.put("atlas", file.toString());
        PandasAtlas.calculate(opts, root, meta, warnings);
    }

    @Test void retainsZeroCategoriesAndUsesFirstNonmissingAgeInEachPanelAndType() throws Exception {
        Path file = input(new short[]{0, 0, 0, 0, 1, 1, 1, 1},
                new byte[]{-1, 0, 1, 2, 0, -1, 3, 4},
                new int[]{0, 1, 0, 1, 0, 0, 1, 1}, new byte[8]);
        calculate(file, Map.of("min-cells", "2"));
        var detail = Files.readAllLines(root.resolve("sample-counts.tsv"));
        assertEquals(1 + (2 + 2) * 3, detail.size());
        assertEquals("level_1_annot\tB and B plasma\tS2\t2\t2\t55-74\t55-74\ttrue\ttrue", detail.get(1));
        assertEquals("level_1_annot\tB and B plasma\tS1\t2\t2\t18-34\t18-34\ttrue\ttrue", detail.get(2));
        assertEquals("level_1_annot\tB and B plasma\tunused\t0\t0\tNA\tNA\tfalse\tfalse", detail.get(3));
        assertEquals("level_1_annot\tNeural\tS2\t2\t1\t18-34\t18-34\ttrue\tfalse", detail.get(4));
        assertEquals("level_1_annot\tNeural\tS1\t2\t0\t23-31_preterm\tNA\ttrue\tfalse", detail.get(5));
        assertEquals("level_2_annot\tX/Y\tS2\t4\t3\t18-34\t18-34\ttrue\ttrue", detail.get(7));
        var summary = Files.readAllLines(root.resolve("summary.tsv"));
        assertEquals(9, summary.size());
        // For the two included samples, panel-wide first ages are both 18-34.
        assertEquals("level_1_annot\tB and B plasma\tall\t4\t2\t2\t1\ttrue\tfalse", summary.get(1));
        assertEquals("level_1_annot\tNeural\tpostnatal\t1\t0\t0\t0\ttrue\ttrue", summary.get(4));
        assertEquals("level_2_annot\tunseen\tpostnatal\t0\t0\t0\t0\ttrue\ttrue", summary.get(8));
        assertEquals(8, meta.get("cells"));
        assertEquals(5, meta.get("postnatal_cells"));
        assertEquals(2, meta.get("missing_age_cells"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Multiple ages")));
    }

    @Test void appliesInclusiveCellAndSampleThresholdsIndependentlyOfTheTotalGate() throws Exception {
        int[] samples = new int[99], broad = new int[99];
        Arrays.fill(samples, 40, 50, 1);
        Arrays.fill(samples, 90, 99, 1);
        Arrays.fill(broad, 50, 99, 1);
        Path file = input(samples, new int[99], broad, new int[99]);
        calculate(file, Map.of());
        var rows = Files.readAllLines(root.resolve("summary.tsv"));
        assertEquals("level_1_annot\tB and B plasma\tall\t50\t2\t2\t1\tfalse\tfalse", rows.get(1));
        assertEquals("level_1_annot\tNeural\tall\t49\t1\t1\t1\ttrue\ttrue", rows.get(3));
        assertEquals(10, meta.get("min_cells"));
        assertEquals(2, meta.get("min_samples"));
        assertEquals(4, meta.get("insufficient_panels"));
    }

    @Test void missingAgesStayInCountsAndExcludedFirstAgeChangesAfterFiltering() throws Exception {
        Path file = input(new int[]{0, 0, 1}, new int[]{2, 1, -1}, new int[3], new int[3]);
        calculate(file, Map.of("min-cells", "1", "min-samples", "3"));
        var detail = Files.readAllLines(root.resolve("sample-counts.tsv"));
        assertEquals("level_1_annot\tB and B plasma\tS2\t2\t1\t14-20_second_trimester\t55-74\ttrue\ttrue", detail.get(1));
        assertEquals("level_1_annot\tB and B plasma\tS1\t1\t1\tNA\tNA\ttrue\ttrue", detail.get(2));
        assertEquals("level_1_annot\tB and B plasma\tpostnatal\t2\t2\t1\t1\ttrue\ttrue",
                Files.readAllLines(root.resolve("summary.tsv")).get(2));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("missing age")));
    }

    @Test void rejectsMissingRequiredCodesOversizedIndicesAndNonintegerCodes() throws IOException {
        int[] ok = {0, 1};
        int[] absent = {0, -1};
        for (Path file : List.of(input(absent, ok, ok, ok), input(ok, ok, absent, ok), input(ok, ok, ok, absent),
                input(ok, new int[]{-2, 0}, ok, ok), input(ok, new int[]{0, 5}, ok, ok),
                input(ok, ok, new long[]{0, 4294967296L}, ok), input(ok, ok, ok, new double[]{0, 1}),
                input(ok, ok, ok, new int[]{0, 0, 0}))) {
            assertThrows(IOException.class, () -> calculate(file, Map.of()));
        }
        assertFalse(Files.exists(root.resolve("summary.tsv")));
        assertFalse(Files.exists(root.resolve("sample-counts.tsv")));
    }

    @Test void rejectsAbsentAndMalformedSourcesAndNonpositiveThresholds() throws IOException {
        assertThrows(NoSuchFileException.class, () -> calculate(root.resolve("missing.h5ad"), Map.of()));
        Path file = root.resolve("missing-columns.h5ad");
        try (var hdf = HdfFile.write(file)) {
            hdf.putGroup("obs").putDataset("sampleID", new String[]{"a", "b"});
        }
        assertThrows(IOException.class, () -> calculate(file, Map.of()));
        for (String option : List.of("min-cells", "min-samples"))
            assertThrows(IllegalArgumentException.class, () -> calculate(file, Map.of(option, "0")));
        assertFalse(Files.exists(root.resolve("sample-counts.tsv")));
    }
}
