/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.sequence.SparseCounts;

final class DecouplerCounts {
    private DecouplerCounts() {}
    static final Set<String> OPTIONS = Set.of("edition", "metadata", "cell-col", "sample-col", "group-col",
            "group-cols", "counts", "mtx", "features", "barcodes", "min-cells", "min-counts", "min-prop",
            "min-samples", "skip-checks", "dtype");
    private record Axes(List<String> genes, List<String> cells) {}

    static void run(Map<String, String> opt, Path dir, Map<String, Object> manifest, List<String> warnings) throws IOException {
        String edition = FollowupSupport.required(opt, "edition");
        if (!Set.of("1.4.0", "1.5.0").contains(edition)) throw new IOException("--edition must be 1.4.0 or 1.5.0");
        String dtype = opt.getOrDefault("dtype", "float32");
        if (!Set.of("float32", "float64").contains(dtype)) throw new IOException("--dtype must be float32 or float64");
        boolean dense = opt.containsKey("counts");
        if (dense && (opt.containsKey("mtx") || opt.containsKey("barcodes") || opt.containsKey("features")))
            throw new IOException("Choose either --counts or the three Matrix Market input files");
        if (opt.containsKey("group-col") && opt.containsKey("group-cols")) throw new IOException("Choose one grouping option");
        List<String> groups = opt.containsKey("group-cols") ? Arrays.asList(opt.get("group-cols").split(",", -1))
                : opt.containsKey("group-col") ? List.of(opt.get("group-col")) : List.of();
        if (new HashSet<>(groups).size() != groups.size()) throw new IOException("Group columns must be distinct");
        var metadata = new DecouplerMetadata(input(opt, "metadata", manifest), opt.getOrDefault("cell-col", "cell"),
                opt.getOrDefault("sample-col", "sample"), groups);
        Path matrix = input(opt, dense ? "counts" : "mtx", manifest);
        Path scratch = dir.resolve("canonical-matrix");
        Axes axes;
        if (dense) {
            axes = readDense(matrix, null, null);
        } else {
            var summary = SparseCounts.canonicalize(matrix, input(opt, "features", manifest), input(opt, "barcodes", manifest),
                    scratch, SparseCounts.Kind.FINITE_VALUE, null, 250_000);
            axes = new Axes(summary.features().stream().map(SparseCounts.Feature::id).toList(), summary.cells());
            manifest.put("input_matrix_entries", summary.inputEntries());
            manifest.put("nonzero_canonical_coordinates", summary.outputEntries());
        }
        var aligned = metadata.align(axes.cells());
        var accumulator = new DecouplerPseudobulk.Accumulator(edition, axes.genes(), aligned.samples(), aligned.groups());
        if (dense) {
            readDense(matrix, axes, accumulator);
        } else {
            readCanonical(scratch.resolve("matrix.mtx"), accumulator);
            FollowupSupport.removeTree(scratch);
        }
        Double minProp = opt.containsKey("min-prop") ? FollowupSupport.number(opt, "min-prop", 0) : null;
        Double minSamples = opt.containsKey("min-samples") ? FollowupSupport.number(opt, "min-samples", 0) : null;
        if ((minProp == null) != (minSamples == null))
            warnings.add("Gene prevalence filtering was skipped. Supply both --min-prop and --min-samples to apply it.");
        var result = accumulator.finish(FollowupSupport.number(opt, "min-cells", 10), FollowupSupport.number(opt, "min-counts", 1000),
                minProp, minSamples, FollowupSupport.bool(opt, "skip-checks", false), dtype.equals("float64"));
        writeMatrices(dir, result);
        writeMetadata(dir, axes.cells(), aligned, result.profiles());
        if (result.profiles().isEmpty() || result.genes().isEmpty())
            warnings.add("The analysis returned " + result.profiles().size() + " profiles and " + result.genes().size()
                    + " genes. Check group membership, raw counts and the selected thresholds before downstream analysis.");
        manifest.put("decoupler_edition", edition);
        manifest.put("aggregation", "sum");
        manifest.put("counts_dtype", dtype);
        manifest.put("input_genes", axes.genes().size());
        manifest.put("input_cells", axes.cells().size());
        manifest.put("retained_genes", result.genes().size());
        manifest.put("retained_profiles", result.profiles().size());
    }

    private static Path input(Map<String, String> opt, String key, Map<String, Object> manifest) throws IOException {
        Path file = Path.of(FollowupSupport.required(opt, key));
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " input " + file);
        manifest.put(key + "_sha256", FollowupSupport.hash(file));
        return file;
    }

    private static Axes readDense(Path file, Axes expected, DecouplerPseudobulk.Accumulator accumulator) throws IOException {
        var cells = new ArrayList<String>();
        var seen = new HashSet<String>();
        try (var in = FollowupSupport.textReader(file); var parser = DecouplerMetadata.TSV.parse(in)) {
            var records = parser.iterator();
            if (!records.hasNext()) throw new IOException("Cell-by-gene matrix is empty");
            var header = records.next().toList();
            if (header.size() < 2) throw new IOException("Cell-by-gene matrix needs a cell ID and at least one gene");
            var genes = header.subList(1, header.size());
            if (genes.stream().anyMatch(String::isEmpty) || new HashSet<>(genes).size() != genes.size())
                throw new IOException("Gene names must be nonempty and unique");
            if (expected != null && !genes.equals(expected.genes())) throw new IOException("Matrix gene order changed during the run");
            int index = 0;
            while (records.hasNext()) {
                var row = records.next();
                if (row.size() != header.size()) throw new IOException("Matrix width differs at record " + row.getRecordNumber());
                String cell = row.get(0);
                if (expected == null) {
                    if (cell.isEmpty() || !seen.add(cell)) throw new IOException("Empty or duplicate matrix cell ID: " + cell);
                    cells.add(cell);
                } else {
                    if (index >= expected.cells().size() || !expected.cells().get(index).equals(cell))
                        throw new IOException("Matrix cell order changed during the run");
                    for (int gene = 0; gene < genes.size(); gene++) {
                        double value;
                        try { value = Double.parseDouble(row.get(gene + 1)); }
                        catch (NumberFormatException ex) { throw new IOException("Invalid value for cell " + cell + ", gene " + genes.get(gene), ex); }
                        if (value != 0) accumulator.add(index, gene, value);
                    }
                }
                index++;
            }
            if (expected != null && index != expected.cells().size()) throw new IOException("Matrix cell count changed during the run");
            return expected == null ? new Axes(genes, cells) : expected;
        }
    }

    private static void readCanonical(Path file, DecouplerPseudobulk.Accumulator accumulator) throws IOException {
        try (var reader = Files.newBufferedReader(file)) {
            String line;
            do { line = reader.readLine(); } while (line != null && line.startsWith("%"));
            if (line == null) throw new IOException("Canonical matrix is missing dimensions");
            while ((line = reader.readLine()) != null) {
                int first = line.indexOf(' ');
                int second = line.indexOf(' ', first + 1);
                int gene = Integer.parseInt(line, 0, first, 10) - 1;
                int cell = Integer.parseInt(line, first + 1, second, 10) - 1;
                accumulator.add(cell, gene, Double.parseDouble(line.substring(second + 1)));
            }
        }
    }

    private static void writeMatrices(Path dir, DecouplerPseudobulk.Result result) throws IOException {
        var header = new ArrayList<>(List.of("profile"));
        header.addAll(result.genes());
        try (var counts = VariantScoreAnalysis.output(dir, "counts.tsv", header.toArray(String[]::new));
             var proportions = VariantScoreAnalysis.output(dir, "proportions.tsv", header.toArray(String[]::new))) {
            for (var profile : result.profiles()) {
                writeRow(counts, profile.name(), profile.values());
                writeRow(proportions, profile.name(), profile.proportions());
            }
        }
    }

    private static void writeRow(VariantScoreAnalysis.TableWriter writer, String profile, double[] values) throws IOException {
        Object[] row = new Object[values.length + 1];
        row[0] = profile;
        for (int i = 0; i < values.length; i++) row[i + 1] = values[i];
        writer.printRecord(row);
    }

    private static void writeMetadata(Path dir, List<String> cells, DecouplerMetadata.Aligned data,
                                      List<DecouplerPseudobulk.Profile> profiles) throws IOException {
        var header = new ArrayList<>(List.of("profile"));
        header.addAll(data.keptHeaders());
        if (data.joinedGroup() != null) header.add(data.joinedGroup());
        header.add("psbulk_n_cells");
        header.add("psbulk_counts");
        var names = new HashMap<DecouplerMetadata.Key, String>();
        try (var meta = VariantScoreAnalysis.output(dir, "metadata.tsv", header.toArray(String[]::new));
             var summary = VariantScoreAnalysis.output(dir, "profiles.tsv", "profile", "sample", "group", "psbulk_n_cells", "psbulk_counts");
             var members = VariantScoreAnalysis.output(dir, "membership.tsv", "cell", "sample", "group", "profile")) {
            for (var p : profiles) {
                var key = new DecouplerMetadata.Key(p.sample(), p.group());
                names.put(key, p.name());
                summary.printRecord(p.name(), p.sample(), p.group(), p.cellCount(), p.totalCount());
                var row = new ArrayList<Object>();
                row.add(p.name());
                for (int col : data.keptIndices()) row.add(data.firstRow().get(key).get(col));
                if (data.joinedGroup() != null) row.add(p.group());
                row.add(p.cellCount());
                row.add(p.totalCount());
                meta.printRecord(row.toArray());
            }
            for (int i = 0; i < cells.size(); i++) {
                String sample = data.samples().get(i);
                String group = data.groups() == null ? null : data.groups().get(i);
                String profile = names.get(new DecouplerMetadata.Key(sample, group));
                if (profile != null) members.printRecord(cells.get(i), sample, group, profile);
            }
        }
    }
}
