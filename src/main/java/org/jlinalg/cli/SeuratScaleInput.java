/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.sequence.SparseCounts;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Read a single assay. Library sizes precede the optional ordered gene subset. */
final class SeuratScaleInput {
    private SeuratScaleInput() {}
    record Data(List<String> cells, List<String> genes, double[][] byGene) {}
    private record Selection(List<String> genes, int[] target) {}
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();

    static Data read(Map<String,String> opts, Map<String,Pin> pins, Path dir,
                     Map<String,Object> manifest) throws IOException {
        boolean dense = pins.containsKey("expression");
        boolean sparse = pins.containsKey("matrix") && pins.containsKey("genes") && pins.containsKey("cells");
        if ((!dense && !sparse) || (dense && (pins.containsKey("matrix") || pins.containsKey("genes")
                || pins.containsKey("cells") || opts.containsKey("feature-type"))))
            throw new IOException("Supply --expression alone or --matrix with --genes and --cells");
        String mode = opts.getOrDefault("normalize", "none");
        boolean log = mode.equals("log");
        if (!log && !mode.equals("none")) throw new IOException("Use --normalize log or none");
        if (!log && opts.containsKey("scale-factor")) throw new IOException("--scale-factor requires --normalize log");
        boolean umi = FollowupSupport.bool(opts, "use-umi", false);
        if (log && umi) throw new IOException("--use-umi true requires --normalize none");
        double factor = log ? number(opts.getOrDefault("scale-factor", "10000"), "scale factor") : 0;
        if (log && (factor <= 0 || factor > Integer.MAX_VALUE || factor != Math.rint(factor)))
            throw new IOException("Use a positive integer --scale-factor no greater than 2147483647");
        List<String> requested = requested(pins.get("features"));
        Data data = dense ? dense(pins.get("expression"), requested, factor, umi, manifest)
                : sparse(pins, dir, opts.get("feature-type"), requested, factor, umi, manifest);
        if (data.genes.contains("cell")) throw new IOException("The output reserves cell for cell IDs. Choose distinct gene IDs");
        for (Pin pin : pins.values()) pin.check();
        manifest.put("input_format", dense ? "expression" : "matrix-market");
        manifest.put("cells", data.cells.size());
        manifest.put("selected_genes", data.genes.size());
        manifest.put("normalization", mode);
        if (log) manifest.put("scale_factor", (int) factor);
        return data;
    }

    private static String id(String text) throws IOException {
        if (text.isBlank() || !text.equals(text.strip()) || text.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use nonblank IDs without padding or control characters");
        return text;
    }

    private static List<String> requested(Pin pin) throws IOException {
        if (pin == null) return null;
        var names = new LinkedHashSet<String>();
        try (var table = open(pin.path(), TSV, "gene")) {
            if (!table.getHeaderNames().equals(List.of("gene"))) throw new IOException("Use only gene in --features");
            for (var row : table) {
                String gene = id(field(row, "gene"));
                if (!names.add(gene)) throw new IOException("Repeated --features gene " + gene);
            }
        }
        if (names.isEmpty()) throw new IOException("Supply at least one gene in --features");
        return List.copyOf(names);
    }

    private static Selection select(List<String> genes, List<String> requested) throws IOException {
        int[] target = new int[genes.size()];
        if (requested == null) {
            Arrays.setAll(target, i -> i);
            return new Selection(List.copyOf(genes), target);
        }
        var needed = new HashMap<String,Integer>();
        for (int i = 0; i < requested.size(); i++) needed.put(requested.get(i), i);
        for (int i = 0; i < genes.size(); i++) {
            Integer j = needed.remove(genes.get(i));
            target[i] = j == null ? -1 : j;
        }
        for (String gene : requested) if (needed.containsKey(gene))
            throw new IOException("Requested gene absent from this assay: " + gene);
        return new Selection(requested, target);
    }

    private static void capacity(int cells, int genes, int selected) throws IOException {
        // Reserve the selected input plus two dense work/output matrices. Leave
        // half the heap for parsing, regression, temporary buffers and the JVM.
        long available = Runtime.getRuntime().maxMemory() / 2 - 160L * cells - 128L * genes - 96L * selected;
        if (available < 0 || (long) cells * selected > available / (3 * Double.BYTES))
            throw new IOException("ScaleData input and outputs exceed the heap budget. Reduce --features or raise -Xmx");
    }

    private static double multiplier(double total, double factor, String cell) throws IOException {
        if (!(total > 0 && Double.isFinite(total) && Double.isFinite(factor / total)))
            throw new IOException("Check the zero or nonfinite library size or log multiplier for cell " + cell);
        return factor / total;
    }

    private static Data dense(Pin expression, List<String> requested, double factor, boolean umi,
                              Map<String,Object> manifest) throws IOException {
        var cells = new LinkedHashSet<String>();
        var rows = new ArrayList<double[]>();
        Selection sel;
        try (var table = open(expression.path(), TSV, "cell")) {
            var header = table.getHeaderNames();
            if (header.size() < 2 || !header.get(0).equals("cell"))
                throw new IOException("Start --expression with cell followed by unique gene IDs");
            for (String name : header) id(name);
            int width = header.size() - 1;
            capacity(1, width, requested == null ? width : requested.size());
            sel = select(header.subList(1, header.size()), requested);
            manifest.put("input_genes", width);
            for (var row : table) {
                String cell = id(field(row, "cell"));
                if (!cells.add(cell)) throw new IOException("Duplicate cell " + cell);
                capacity(cells.size(), width, sel.genes.size());
                double[] values = new double[sel.genes.size()];
                double total = 0, correction = 0;
                for (int i = 0; i < width; i++) {
                    int j = sel.target[i];
                    double x = number(row.get(i + 1), header.get(i + 1));
                    if (x < 0 && (factor > 0 || umi))
                        throw new IOException("Negative expression in cell " + cell + " for " + header.get(i + 1));
                    if (j >= 0) values[j] = x;
                    if (factor > 0 && x != 0) {
                        // Match the canonical sparse totals, including genes omitted from --features.
                        double adjusted = x - correction, sum = total + adjusted;
                        correction = (sum - total) - adjusted;
                        total = sum;
                    }
                }
                if (factor > 0) {
                    double scale = multiplier(total, factor, cell);
                    for (int j = 0; j < values.length; j++) values[j] = Math.log1p(values[j] * scale);
                }
                rows.add(values);
            }
        }
        if (cells.isEmpty()) throw new IOException("Supply at least one cell in --expression");
        double[][] output = new double[sel.genes.size()][cells.size()];
        for (int i = 0; i < rows.size(); i++) {
            double[] row = rows.get(i);
            for (int j = 0; j < row.length; j++) output[j][i] = row[j];
        }
        return new Data(List.copyOf(cells), sel.genes, output);
    }

    // Check the declared dimensions before loading either 10x ID table or sorting
    // the entries. A modality filter may further reduce the selected gene count.
    private static void preflight(Pin matrix, String type, List<String> requested) throws IOException {
        try (var in = FollowupSupport.textReader(matrix.path())) {
            in.readLine();
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank() || line.stripLeading().startsWith("%")) continue;
                String[] shape = line.strip().split("\\s+");
                if (shape.length != 3) throw new IOException("Supply three Matrix Market dimensions");
                int genes = positive(shape[0], "gene count"), cells = positive(shape[1], "cell count");
                int selected = requested == null ? (type == null ? genes : 1) : requested.size();
                capacity(cells, genes, selected);
                return;
            }
            throw new IOException("Missing Matrix Market dimensions");
        }
    }

    private static Data sparse(Map<String,Pin> pins, Path dir, String type, List<String> requested,
                               double factor, boolean umi, Map<String,Object> manifest) throws IOException {
        if (type != null) id(type);
        preflight(pins.get("matrix"), type, requested);
        Path temp = Files.createTempDirectory(dir, "scale-input-");
        try {
            Path canonical = temp.resolve("canonical");
            var counts = SparseCounts.canonicalize(pins.get("matrix").path(), pins.get("genes").path(),
                    pins.get("cells").path(), canonical, factor > 0 || umi ? SparseCounts.Kind.NONNEGATIVE_ESTIMATE : SparseCounts.Kind.FINITE_VALUE,
                    type, 500_000);
            var genes = counts.features();
            if (type != null && genes.get(0).type().isEmpty())
                throw new IOException("Supply feature types in column three of --genes before using --feature-type");
            if (genes.stream().anyMatch(f -> !f.type().equals(genes.get(0).type())))
                throw new IOException("Mixed modalities. Select a single assay with --feature-type");
            if (type != null) manifest.put("feature_type", type);
            manifest.put("input_genes", genes.size());
            manifest.put("excluded_other_features", counts.excludedFeatures());
            manifest.put("canonical_entries", counts.outputEntries());
            List<String> cells = counts.cells();
            capacity(cells.size(), genes.size(), requested == null ? genes.size() : requested.size());
            Selection sel = select(genes.stream().map(SparseCounts.Feature::id).toList(), requested);
            if (sel.genes.contains("cell")) throw new IOException("Gene ID cell conflicts with the output header");
            double[] scales = factor > 0 ? counts.cellTotals() : null;
            if (scales != null) for (int c = 0; c < cells.size(); c++)
                scales[c] = multiplier(scales[c], factor, cells.get(c));
            double[][] values = new double[sel.genes.size()][cells.size()];
            try (var in = Files.newBufferedReader(canonical.resolve("matrix.mtx"))) {
                in.readLine();
                in.readLine();
                if (!(genes.size() + " " + cells.size() + " " + counts.outputEntries()).equals(in.readLine()))
                    throw new IOException("Unexpected canonical matrix dimensions");
                for (long i = 0; i < counts.outputEntries(); i++) {
                    String line = in.readLine();
                    if (line == null) throw new IOException("Truncated canonical matrix");
                    int a = line.indexOf(' '), b = line.indexOf(' ', a + 1);
                    int g = Integer.parseInt(line, 0, a, 10) - 1;
                    int c = Integer.parseInt(line, a + 1, b, 10) - 1;
                    int j = sel.target[g];
                    double x = Double.parseDouble(line.substring(b + 1));
                    if (j >= 0) values[j][c] = scales == null ? x : Math.log1p(x * scales[c]);
                }
                if (in.readLine() != null) throw new IOException("Extra canonical matrix entries");
            }
            return new Data(cells, sel.genes, values);
        } finally {
            FollowupSupport.removeTree(temp);
        }
    }
}
