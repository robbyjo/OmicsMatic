/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Inner coordinate join, control medians and unweighted median of Y-target ratios in release v1. */
final class MoscoverNativeNormalize {
    private record Interval(String chrom, long start, long end) {}
    private record Group(Interval interval, int row, boolean control, String subclass) {}
    private record Coverage(Interval interval, int row, double depth) {}
    private record Target(Coverage region, Group group) {}
    private record Summary(int count, double median) {}

    private MoscoverNativeNormalize() {}

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String id = FollowupSupport.required(options, "id");
        if (id.isBlank() || id.indexOf('\t') >= 0 || id.indexOf('\n') >= 0 || id.indexOf('\r') >= 0) {
            throw new IOException("Provide a nonempty single-field --id");
        }
        List<Group> rows = readGroups(Path.of(FollowupSupport.required(options, "groups")));
        var groups = new HashMap<Interval,List<Group>>();
        boolean numericLabels = rows.stream().map(Group::subclass).allMatch(MoscoverNativeNormalize::numericLabel);
        int discordant = 0;
        var controlValues = new LinkedHashMap<String,List<Double>>();
        for (Group original : rows) {
            String key = original.subclass();
            if (numericLabels && !key.equals("NA")) {
                double value = Double.parseDouble(key);
                key = value == 0 ? "0" : Double.toString(value).replaceFirst("\\.0$", "");
            }
            Group group = new Group(original.interval(), original.row(), original.control(), key);
            groups.computeIfAbsent(group.interval(), k -> new ArrayList<>()).add(group);
            controlValues.computeIfAbsent(key, k -> new ArrayList<>());
            if (group.control() == group.interval().chrom().equals("chrY")) discordant++;
        }
        Path regions = Path.of(FollowupSupport.required(options, "regions"));
        var targets = new ArrayList<Target>();
        var matched = new HashSet<Interval>();
        var regionKeys = new HashSet<Interval>();
        int regionCount = 0;
        int unmatchedCoverage = 0;
        long matchedPairs = 0;
        try (var reader = FollowupSupport.textReader(regions)) {
            String line;
            int number = 0;
            while ((line = reader.readLine()) != null) {
                number++;
                if (skip(line)) continue;
                String[] cells = line.strip().split("\\s+");
                if (cells.length != 4) throw new IOException("Expected four headerless mosdepth fields at " + regions + " row " + number);
                Interval interval = interval(cells, regions, number);
                double depth = MoscoverNativeCli.number(cells[3], "Coverage at row " + number);
                if (depth < 0) throw new IOException("Median sequencing depth must be nonnegative at row " + number);
                regionCount++;
                regionKeys.add(interval);
                List<Group> hits = groups.get(interval);
                if (hits == null) {
                    unmatchedCoverage++;
                    continue;
                }
                matched.add(interval);
                Coverage region = new Coverage(interval, number, depth);
                for (Group group : hits) {
                    matchedPairs++;
                    if (group.control()) controlValues.get(group.subclass()).add(depth);
                    if (interval.chrom().equals("chrY")) targets.add(new Target(region, group));
                }
            }
        }
        if (regionCount == 0) throw new IOException("No coverage rows in " + regions);
        var summaries = new LinkedHashMap<String,Summary>();
        try (var writer = Files.newBufferedWriter(work.resolve("groups.tsv"))) {
            writer.write("subclass\tmatched_control_rows\tmedian_norm\n");
            for (var entry : controlValues.entrySet()) {
                double[] values = entry.getValue().stream().mapToDouble(Double::doubleValue).toArray();
                double median = MoscoverNativeCli.median(values);
                var summary = new Summary(values.length, median);
                summaries.put(entry.getKey(), summary);
                writer.write(entry.getKey() + "\t" + summary.count() + "\t" + MoscoverNativeCli.field(median));
                writer.newLine();
            }
        }
        double[] ratios = new double[targets.size()];
        int noDenominator = 0;
        int zeroDenominator = 0;
        try (var writer = Files.newBufferedWriter(work.resolve("targets.tsv"))) {
            writer.write("chrom\tstart\tend\tsubclass\tregions_row\tgroups_row\tcoverage\tmedian_norm\tchrY_norm\n");
            for (int i = 0; i < targets.size(); i++) {
                Target target = targets.get(i);
                Coverage region = target.region();
                Group group = target.group();
                Interval interval = region.interval();
                Summary controls = summaries.get(group.subclass());
                double median = controls.median();
                if (Double.isNaN(median)) noDenominator++;
                if (median == 0) zeroDenominator++;
                ratios[i] = region.depth() / median;
                writer.write(String.join("\t", interval.chrom(), Long.toString(interval.start()), Long.toString(interval.end()),
                        group.subclass(), Integer.toString(region.row()), Integer.toString(group.row()),
                        MoscoverNativeCli.field(region.depth()), MoscoverNativeCli.field(median), MoscoverNativeCli.field(ratios[i])));
                writer.newLine();
            }
        }
        double score = MoscoverNativeCli.median(ratios);
        Files.writeString(work.resolve("score.tsv"), "id\tchrY_norm\n" + id + "\t" + MoscoverNativeCli.field(score) + "\n");
        long unmatchedGroups = rows.stream().filter(g -> !matched.contains(g.interval())).count();
        if (unmatchedCoverage > 0 || unmatchedGroups > 0) {
            warnings.add("The source inner join omitted " + unmatchedCoverage + " region rows and " + unmatchedGroups + " group rows. Check the assembly and capture panel.");
        }
        if (regionCount > regionKeys.size() || rows.size() > groups.size()) {
            warnings.add("Repeated coordinates were matched with their full multiplicity, as in the original coordinate merge.");
        }
        if (discordant > 0) warnings.add(discordant + " group rows have a control flag inconsistent with chromosome chrY; control membership uses the flag, and Y-target membership uses the chromosome.");
        if (targets.isEmpty()) warnings.add("No matched chrY targets; the median is NA.");
        if (noDenominator > 0 || zeroDenominator > 0) warnings.add("Matched Y rows with missing control median: " + noDenominator + "; with zero control median: " + zeroDenominator + ". Source division and median rules are preserved.");
        if (!Double.isFinite(score)) warnings.add("The source score is " + MoscoverNativeCli.field(score) + ". Review targets.tsv before cohort estimation.");
        manifest.put("coverage_rows", regionCount);
        manifest.put("group_rows", rows.size());
        manifest.put("joined_rows", matchedPairs);
        manifest.put("matched_Y_rows", targets.size());
        manifest.put("unmatched_coverage_rows", unmatchedCoverage);
        manifest.put("unmatched_group_rows", unmatchedGroups);
        manifest.put("sample_id", id);
    }

    private static boolean skip(String line) {
        return line.isBlank() || line.stripLeading().startsWith("#");
    }

    private static List<Group> readGroups(Path file) throws IOException {
        var groups = new ArrayList<Group>();
        try (var reader = FollowupSupport.textReader(file)) {
            int row = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                row++;
                if (skip(line)) continue;
                String[] cells = line.split("\t", -1);
                if (cells.length != 5) throw new IOException("Expected five headerless tab-separated group fields at " + file + " row " + row);
                double flag = MoscoverNativeCli.number(cells[3], "chrY flag at row " + row);
                if (flag != 0 && flag != 1) throw new IOException("Expected chrY flag 0 or 1 at group row " + row);
                String subclass = cells[4].strip();
                if (subclass.isEmpty()) throw new IOException("Empty subclass at group row " + row + "; use NA for a missing label");
                groups.add(new Group(interval(cells, file, row), row, flag == 0, subclass));
            }
        }
        if (groups.isEmpty()) throw new IOException("No group rows in " + file);
        return groups;
    }

    private static boolean numericLabel(String text) {
        if (text.equals("NA")) return true;
        try {
            return Double.isFinite(Double.parseDouble(text));
        } catch (NumberFormatException e) {
            return false;
        }
    }

    private static Interval interval(String[] cells, Path path, int row) throws IOException {
        try {
            long start = Long.parseLong(cells[1]);
            long end = Long.parseLong(cells[2]);
            if (!cells[0].isBlank() && start >= 0 && end > start) return new Interval(cells[0], start, end);
        } catch (NumberFormatException ignored) {
            // Nonintegral fields and an accidental BED header are reported at their source row.
        }
        throw new IOException("Invalid BED coordinate at " + path + " row " + row);
    }
}
