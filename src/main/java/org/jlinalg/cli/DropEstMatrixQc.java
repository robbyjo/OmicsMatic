/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.csv.CSVFormat;
import org.jlinalg.sequence.SparseCounts;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Summarize already-counted sparse cell-by-gene data with explicit axis identities. */
final class DropEstMatrixQc {
    private DropEstMatrixQc() {}

    static final String HELP = """
            dropest matrix-qc --matrix COUNTS.mtx[.gz] --cells CELLS.csv[.gz]
                --genes GENES.csv[.gz] --orientation genes-by-cells|cells-by-genes --out NEW
                [--groups GROUPS.tsv[.gz]]
            Supply a headerless CSV with one unique cell ID per line. The gene CSV has one label
            per line or contiguous zero-based index,label rows. Repeated gene labels retain
            distinct indices. Optional groups require header cell_id<TAB>group and exactly one
            assignment per cell. The matrix must contain nonnegative integer molecular counts.
            Coalesce duplicate coordinates and count detected genes only where the sum is positive.
            cells.tsv and genes.tsv give per-axis counts, summary.tsv totals, and groups.tsv
            (if supplied) gives cell counts, total molecules and positive gene-cell pairs.
            """;
    private static final Set<String> OPTIONS = Set.of("matrix", "cells", "genes", "orientation", "groups", "out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length <= 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("dropEst", "matrix-qc", options, out, err,
                    (work, manifest, warnings) -> analyze(options, work, manifest));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See dropest matrix-qc --help.");
            return 2;
        }
    }

    private static List<String> labels(Path file, boolean genes) throws IOException {
        var labels = new ArrayList<String>();
        var seen = new HashSet<String>();
        int columns = -1;
        try (var in = FollowupSupport.textReader(file); var csv = CSVFormat.RFC4180.parse(in)) {
            for (var record : csv) {
                if (columns < 0) columns = record.size();
                if (record.size() != columns || !(columns == 1 || genes && columns == 2)) {
                    throw new IOException("Unexpected axis CSV layout at row " + record.getRecordNumber());
                }
                if (columns == 2 && !record.get(0).equals(Integer.toString(labels.size()))) {
                    throw new IOException("Expected contiguous zero-based gene index " + labels.size());
                }
                String label = record.get(columns - 1);
                if (label.isBlank() || label.chars().anyMatch(Character::isISOControl)) {
                    throw new IOException("Empty or control-character axis label at row " + record.getRecordNumber());
                }
                if (!genes && !seen.add(label)) throw new IOException("Duplicate cell ID " + label);
                labels.add(label);
            }
        }
        if (labels.isEmpty()) throw new IOException("Empty axis file " + file);
        return labels;
    }

    private static Map<String,String> groups(Path file, List<String> cells) throws IOException {
        var values = new HashMap<String,String>();
        var eligible = new HashSet<>(cells);
        try (var in = FollowupSupport.textReader(file)) {
            if (!"cell_id\tgroup".equals(in.readLine())) throw new IOException("Expected cell_id and group header");
            String line;
            while ((line = in.readLine()) != null) {
                String[] row = line.split("\t", -1);
                if (row.length != 2 || !eligible.contains(row[0]) || row[1].isBlank()
                        || values.putIfAbsent(row[0], row[1]) != null) {
                    throw new IOException("Invalid or repeated grouping row: " + line);
                }
            }
        }
        if (values.size() != cells.size()) throw new IOException("Supply a group for every cell");
        return values;
    }

    private static Path ordinalFile(Path file, int size) throws IOException {
        try (var out = Files.newBufferedWriter(file)) {
            for (int i = 0; i < size; i++) {
                out.write(Integer.toString(i));
                out.newLine();
            }
        }
        return file;
    }

    private static void analyze(Map<String,String> options, Path work, Map<String,Object> manifest) throws IOException {
        String orientation = FollowupSupport.required(options, "orientation");
        boolean genesFirst = switch (orientation) {
            case "genes-by-cells" -> true;
            case "cells-by-genes" -> false;
            default -> throw new IOException("Orientation must be genes-by-cells or cells-by-genes");
        };
        var cells = labels(Path.of(FollowupSupport.required(options, "cells")), false);
        var genes = labels(Path.of(FollowupSupport.required(options, "genes")), true);
        Map<String,String> groups = options.containsKey("groups") ? groups(Path.of(options.get("groups")), cells) : Map.of();
        Path scratch = Files.createDirectory(work.resolve("canonical-work"));
        Path ordinalGenes = ordinalFile(scratch.resolve("gene-ordinals"), genes.size());
        Path ordinalCells = ordinalFile(scratch.resolve("cell-ordinals"), cells.size());
        Path canonical = scratch.resolve("matrix");
        SparseCounts.Summary counts = SparseCounts.canonicalize(Path.of(FollowupSupport.required(options, "matrix")),
                genesFirst ? ordinalGenes : ordinalCells, genesFirst ? ordinalCells : ordinalGenes,
                canonical, SparseCounts.Kind.RAW_UMI, null, 500_000);

        // The shared canonicalizer has merged all duplicate coordinates and removed explicit zeros.
        long[] cellTotals = new long[cells.size()], geneTotals = new long[genes.size()];
        int[] detected = new int[cells.size()], expressing = new int[genes.size()];
        long molecules = 0;
        try (var in = Files.newBufferedReader(canonical.resolve("matrix.mtx"))) {
            String line;
            do { line = in.readLine(); } while (line != null && line.startsWith("%"));
            if (line == null) throw new IOException("Missing canonical matrix dimensions");
            while ((line = in.readLine()) != null) {
                int first = line.indexOf(' '), second = line.indexOf(' ', first + 1);
                int row = Integer.parseInt(line, 0, first, 10) - 1;
                int col = Integer.parseInt(line, first + 1, second, 10) - 1;
                long value = Long.parseLong(line, second + 1, line.length(), 10);
                int cell = genesFirst ? col : row, gene = genesFirst ? row : col;
                cellTotals[cell] = Math.addExact(cellTotals[cell], value);
                geneTotals[gene] = Math.addExact(geneTotals[gene], value);
                molecules = Math.addExact(molecules, value);
                detected[cell]++;
                expressing[gene]++;
            }
        }
        FollowupSupport.removeTree(scratch);
        try (var out = VariantScoreAnalysis.output(work, "summary.tsv", "cells", "genes", "total_molecules",
                "positive_gene_cell_pairs", "input_coordinates", "explicit_zero_coordinates")) {
            out.printRecord(cells.size(), genes.size(), molecules, counts.outputEntries(), counts.inputEntries(), counts.zeroInputEntries());
        }
        var byGroup = new LinkedHashMap<String,long[]>();
        try (var out = VariantScoreAnalysis.output(work, "cells.tsv", "cell_index", "cell_id", "molecules", "detected_genes", "group")) {
            for (int i = 0; i < cells.size(); i++) {
                String group = groups.getOrDefault(cells.get(i), "");
                out.printRecord(i, cells.get(i), cellTotals[i], detected[i], group);
                if (!groups.isEmpty()) {
                    long[] entry = byGroup.computeIfAbsent(group, key -> new long[3]);
                    entry[0]++;
                    entry[1] = Math.addExact(entry[1], cellTotals[i]);
                    entry[2] += detected[i];
                }
            }
        }
        try (var out = VariantScoreAnalysis.output(work, "genes.tsv", "gene_index", "gene", "molecules", "expressing_cells")) {
            for (int i = 0; i < genes.size(); i++) out.printRecord(i, genes.get(i), geneTotals[i], expressing[i]);
        }
        if (!groups.isEmpty()) {
            try (var out = VariantScoreAnalysis.output(work, "groups.tsv", "group", "cells", "molecules", "positive_gene_cell_pairs")) {
                for (var entry : byGroup.entrySet()) {
                    long[] values = entry.getValue();
                    out.printRecord(entry.getKey(), values[0], values[1], values[2]);
                }
            }
        }
        manifest.put("matrix_orientation", orientation);
        manifest.put("positive_gene_cell_pairs", counts.outputEntries());
        manifest.put("total_molecules", molecules);
    }
}
