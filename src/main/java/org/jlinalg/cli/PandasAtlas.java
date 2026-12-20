/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import java.io.IOException;
import java.io.Writer;
import java.lang.reflect.Array;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;

/** R046 notebook 02a-d sample eligibility and categorical age summaries, without fitting the variance models. */
final class PandasAtlas {
    private static final List<String> EXCLUDED = List.of(
            "14-20_second_trimester", "23-31_preterm", "6-13_first_trimester");
    private static final int MIN_TOTAL = 50;

    private PandasAtlas() {}

    private record Column(String name, String[] labels, int[] codes) {
        String value(int code) {
            return code < 0 ? "NA" : labels[code];
        }
    }

    private static Dataset vector(Group group, String name) throws IOException {
        if (!(group.getChild(name) instanceof Dataset ds) || ds.getDimensionsAsLong().length != 1
                || ds.getDimensionsAsLong()[0] > Integer.MAX_VALUE)
            throw new IOException("Expected a one-dimensional " + name + " dataset under " + group.getPath());
        return ds;
    }

    private static Column read(Group obs, String name, int expected) throws IOException {
        if (!(obs.getChild(name) instanceof Group field))
            throw new IOException("Supply the categorical /obs/" + name + " group with codes and categories.");
        Dataset categories = vector(field, "categories");
        Dataset codes = vector(field, "codes");
        int n = codes.getDimensions()[0];
        if (n == 0 || (expected >= 0 && expected != n))
            throw new IOException("Require nonempty, equal-length observation columns. Check " + name + ".");
        boolean age = name.equals("age_unified");
        String[] labels;
        if (categories.getDimensions()[0] == 0 && age) labels = new String[0];
        else if (categories.getDataFlat() instanceof String[] strings) labels = strings;
        else throw new IOException("Expected string categories for " + name + ".");
        var unique = new HashSet<String>();
        for (String label : labels) {
            if (label == null || label.isBlank() || label.chars().anyMatch(Character::isISOControl)
                    || (age && label.equals("NA")) || !unique.add(label))
                throw new IOException("Require distinct, nonblank categories without controls in " + name
                        + ". Use code -1 for missing age, not an NA category.");
        }
        Object data = codes.getDataFlat();
        if (!(data instanceof byte[] || data instanceof short[] || data instanceof int[] || data instanceof long[]))
            throw new IOException("Expected integer category codes for " + name + ".");
        int[] indices = new int[n];
        for (int i = 0; i < n; i++) {
            long code = Array.getLong(data, i);
            if (code < (age ? -1 : 0) || code >= labels.length)
                throw new IOException("Invalid or missing " + name + " code at observation " + (i + 1)
                        + ". Only age_unified permits -1.");
            indices[i] = (int) code;
        }
        return new Column(name, labels, indices);
    }

    // A pandas "first" aggregation skips nulls, but preserves observation order.
    private static final class Panel {
        final String name;
        final int[] counts;
        final int[] firstAge;
        final int[] sampleAge;
        final int width;

        Panel(String name, int labels, int samples) {
            this.name = name;
            width = samples;
            counts = new int[Math.multiplyExact(labels, samples)];
            firstAge = new int[counts.length];
            sampleAge = new int[samples];
            Arrays.fill(firstAge, -1);
            Arrays.fill(sampleAge, -1);
        }

        void add(int label, int sample, int age) {
            int pos = label * width + sample;
            counts[pos]++;
            if (firstAge[pos] < 0) firstAge[pos] = age;
            if (sampleAge[sample] < 0) sampleAge[sample] = age;
        }

        boolean summarize(Writer out, Column level, int label, int minCells, int minSamples) throws IOException {
            int cells = 0, samples = 0, withAge = 0;
            var ages = new HashSet<Integer>();
            for (int sample = 0; sample < width; sample++) {
                int pos = label * width + sample;
                cells += counts[pos];
                if (counts[pos] < minCells) continue;
                samples++;
                // Notebook 02a uses the within-type mask, then nunique on the
                // panel-wide first age for each of those included samples.
                if (firstAge[pos] >= 0) {
                    withAge++;
                    ages.add(sampleAge[sample]);
                }
            }
            FollowupSupport.row(out, new String[]{level.name, level.labels[label], name, Integer.toString(cells),
                    Integer.toString(samples), Integer.toString(withAge), Integer.toString(ages.size()),
                    Boolean.toString(cells < MIN_TOTAL), Boolean.toString(samples < minSamples)});
            return cells < MIN_TOTAL || samples < minSamples;
        }
    }

    static void calculate(Map<String, String> options, Path dir, Map<String, Object> manifest,
                          List<String> warnings) throws Exception {
        int minCells = FollowupSupport.integer(options, "min-cells", 10, 1, Integer.MAX_VALUE);
        int minSamples = FollowupSupport.integer(options, "min-samples", 2, 1, Integer.MAX_VALUE);
        Path file = Path.of(FollowupSupport.required(options, "atlas"));
        if (Files.notExists(file)) throw new NoSuchFileException(file.toString());
        if (!Files.isRegularFile(file)) throw new IOException("Supply a readable H5AD file with categorical obs.");
        Column samples, ages, level1, level2;
        try (var hdf = new HdfFile(file)) {
            if (!(hdf.getChild("obs") instanceof Group obs)) throw new IOException("Missing H5AD /obs group.");
            samples = read(obs, "sampleID", -1);
            int n = samples.codes.length;
            ages = read(obs, "age_unified", n);
            level1 = read(obs, "level_1_annot", n);
            level2 = read(obs, "level_2_annot", n);
        }
        boolean[] exclude = new boolean[ages.labels.length];
        for (int i = 0; i < exclude.length; i++) exclude[i] = EXCLUDED.contains(ages.labels[i]);
        int missing = 0, retained = 0;
        for (int age : ages.codes) {
            if (age < 0) missing++;
            if (age < 0 || !exclude[age]) retained++;
        }
        int width = samples.labels.length;
        int insufficient = 0;
        boolean conflicting = false;
        try (var detail = Files.newBufferedWriter(dir.resolve("sample-counts.tsv"), StandardOpenOption.CREATE_NEW);
             var summary = Files.newBufferedWriter(dir.resolve("summary.tsv"), StandardOpenOption.CREATE_NEW)) {
            detail.write("level\tcell_type\tsampleID\tall_cells\tpostnatal_cells\tall_age\tpostnatal_age\tall_pass\tpostnatal_pass\n");
            summary.write("level\tcell_type\tpanel\tcells\tsamples\tsamples_with_age\tunique_ages\tinsufficient_cells\tinsufficient_samples\n");
            for (Column level : List.of(level1, level2)) {
                Panel all = new Panel("all", level.labels.length, width);
                Panel post = new Panel("postnatal", level.labels.length, width);
                for (int i = 0; i < samples.codes.length; i++) {
                    int label = level.codes[i], sample = samples.codes[i], age = ages.codes[i];
                    all.add(label, sample, age);
                    if (age >= 0 && all.sampleAge[sample] != age) conflicting = true;
                    // Negated pandas isin retains missing ages.
                    if (age < 0 || !exclude[age]) post.add(label, sample, age);
                }
                for (int label = 0; label < level.labels.length; label++) {
                    for (int sample = 0; sample < width; sample++) {
                        int pos = label * width + sample;
                        FollowupSupport.row(detail, new String[]{level.name, level.labels[label], samples.labels[sample],
                                Integer.toString(all.counts[pos]), Integer.toString(post.counts[pos]),
                                ages.value(all.firstAge[pos]), ages.value(post.firstAge[pos]),
                                Boolean.toString(all.counts[pos] >= minCells), Boolean.toString(post.counts[pos] >= minCells)});
                    }
                    if (all.summarize(summary, level, label, minCells, minSamples)) insufficient++;
                    if (post.summarize(summary, level, label, minCells, minSamples)) insufficient++;
                }
            }
        }
        manifest.put("cells", samples.codes.length);
        manifest.put("sample_categories", width);
        manifest.put("level_1_categories", level1.labels.length);
        manifest.put("level_2_categories", level2.labels.length);
        manifest.put("missing_age_cells", missing);
        manifest.put("postnatal_cells", retained);
        manifest.put("excluded_age_categories", EXCLUDED);
        manifest.put("min_total_cells", MIN_TOTAL);
        manifest.put("min_cells", minCells);
        manifest.put("min_samples", minSamples);
        manifest.put("insufficient_panels", insufficient);
        if (missing > 0) warnings.add("The postnatal filter retained " + missing
                + " cells with missing age. Check age_unified before interpreting that subset.");
        if (conflicting) warnings.add("Multiple ages occurred within a sample. Check metadata order and the first nonmissing ages.");
        if (insufficient > 0) warnings.add(insufficient + " cell-type panels have fewer than 50 cells or too few qualifying samples."
                + " Retain these counts for review and exclude the flagged panels from interpretation.");
        if (minCells != 10 || minSamples != 2)
            warnings.add("Custom thresholds differ from the R046 defaults of 10 cells per sample and 2 samples per cell type.");
    }
}
