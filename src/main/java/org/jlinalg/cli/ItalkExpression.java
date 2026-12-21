/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** iTALK rawParse and FindLR on already measured human expression and differential-expression tables. */
final class ItalkExpression {
    private ItalkExpression() {}

    static void run(String mode, Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var data = new GwasCatalogTables(opts, manifest);
        switch (mode) {
            case "top" -> top(opts, dir, manifest);
            case "find" -> find(opts, dir, data, manifest, warnings);
            default -> throw new IOException("Choose top or find");
        }
        data.check();
    }

    // R compares numeric zeroes as equal, even when a parsed value has a negative sign bit.
    private static double number(String text, String field, int line) throws IOException {
        try {
            for (int i = 0; i < text.length(); i++)
                if ("0123456789+-.eE".indexOf(text.charAt(i)) < 0) throw new NumberFormatException();
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value == 0 ? 0 : value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite number in " + field + " at line " + line);
    }

    private static String label(String text, String field, int line) throws IOException {
        if (text.isBlank() || text.equals("NA") || !text.equals(text.strip()))
            throw new IOException("Missing or padded " + field + " at line " + line);
        return text;
    }

    /** Means stream across cells. Only a median request retains individual measurements. */
    private static final class Group {
        final List<double[]> cells;
        final double[] sum, correction;
        int size;

        Group(int width, boolean median) {
            cells = median ? new ArrayList<>() : null;
            sum = new double[width];
            correction = median ? null : new double[width];
        }

        void add(double[] values) {
            size++;
            if (cells != null) {
                cells.add(values);
                return;
            }
            for (int j = 0; j < values.length; j++) {
                double a = sum[j], b = values[j], total = a + b;
                correction[j] += Math.abs(a) >= Math.abs(b) ? (a - total) + b : (b - total) + a;
                sum[j] = total;
            }
        }

        double[] summarize() throws IOException {
            if (cells == null) {
                for (int j = 0; j < sum.length; j++) {
                    sum[j] = (sum[j] + correction[j]) / size;
                    if (!Double.isFinite(sum[j])) throw new IOException("Mean overflow. Check expression scale");
                }
            } else {
                double[] values = new double[size];
                for (int j = 0; j < sum.length; j++) {
                    for (int i = 0; i < size; i++) values[i] = cells.get(i)[j];
                    Arrays.sort(values);
                    double a = values[(size - 1) / 2], b = values[size / 2];
                    sum[j] = Double.isFinite(a + b) ? (a + b) / 2 : a / 2 + b / 2;
                }
                cells.clear();
            }
            return sum;
        }
    }

    private static void top(Map<String,String> opts, Path dir, Map<String,Object> manifest) throws IOException {
        int percent = integer(opts, "percent", 50, 1, 100);
        String stat = opts.getOrDefault("stat", "mean");
        if (!stat.equals("mean") && !stat.equals("median")) throw new IOException("Choose mean or median");
        var pin = AnalysisFileSupport.input(opts, "input");
        manifest.put("input_sha256", pin.sha256());
        var groups = new LinkedHashMap<String,Group>();
        String[] genes;
        try (var in = textReader(pin.path())) {
            String head = in.readLine();
            if (head == null) throw new IOException("Missing expression header");
            String[] names = head.replaceFirst("^\uFEFF", "").split("\t", -1);
            int type = Arrays.asList(names).indexOf("cell_type");
            if (names.length < 2 || type < 0 || new HashSet<>(Arrays.asList(names)).size() != names.length)
                throw new IOException("Supply cell_type and one or more unique gene columns");
            genes = new String[names.length - 1];
            for (int j = 0; j < genes.length; j++)
                genes[j] = label(names[j < type ? j : j + 1], "gene", 1);
            int line = 1;
            for (String row; (row = in.readLine()) != null; ) {
                line++;
                String[] fields = row.split("\t", -1);
                if (fields.length != names.length) throw new IOException("Ragged expression table at line " + line);
                String cell = label(fields[type], "cell_type", line);
                double[] values = new double[genes.length];
                for (int j = 0; j < genes.length; j++)
                    values[j] = number(fields[j < type ? j : j + 1], genes[j], line);
                groups.computeIfAbsent(cell, k -> new Group(genes.length, stat.equals("median"))).add(values);
            }
        }
        if (groups.isEmpty()) throw new IOException("No cells in expression table");
        int keep = (int)((genes.length * (long)percent + 99) / 100);
        try (var out = output(dir, "genes.tsv", "gene", "exprs", "cell_type")) {
            for (var group : groups.entrySet()) {
                double[] values = group.getValue().summarize();
                // Start every group in input column order. Stable sort truncates rather than extending ties.
                Integer[] order = new Integer[genes.length];
                Arrays.setAll(order, j -> j);
                Arrays.sort(order, (a, b) -> values[a] == values[b] ? 0 : Double.compare(values[b], values[a]));
                for (int rank = 0; rank < keep; rank++) {
                    int j = order[rank];
                    out.printRecord(genes[j], values[j], group.getKey());
                }
            }
        }
        pin.check();
        manifest.put("stat", stat);
        manifest.put("percent", percent);
        manifest.put("cell_types", groups.size());
        manifest.put("input_genes", genes.length);
        manifest.put("genes_per_type", keep);
    }

    private record Measure(double value, double q, String cell) {}
    private record Symbols(String ligand, String receptor) {}

    private static Map<String,Set<Measure>> measured(Map<String,String> opts, String name, boolean deg,
                                                   Map<String,Object> manifest) throws IOException {
        var index = new HashMap<String,Set<Measure>>();
        String column = deg ? "logFC" : "exprs";
        var pin = AnalysisFileSupport.input(opts, name);
        manifest.put(name + "_sha256", pin.sha256());
        // Read the quoted TSV produced by the project table writer, including quoted symbols.
        try (var table = AnalysisFileSupport.open(pin.path(), "gene", column, "cell_type")) {
            if (deg && !table.getHeaderNames().contains("q.value"))
                throw new IOException("Supply q.value for " + name);
            for (var row : table) {
                int line = Math.toIntExact(row.getRecordNumber() + 1);
                String gene = label(AnalysisFileSupport.field(row, "gene"), "gene", line);
                String cell = label(AnalysisFileSupport.field(row, "cell_type"), "cell_type", line);
                double value = number(row.get(column), column, line);
                double q = 0;
                if (deg) {
                    String raw = row.get("q.value");
                    if (GwasCatalogTables.fraction(raw) == null)
                        throw new IOException("Expected q.value in [0,1] at line " + line);
                    q = number(raw, "q.value", line);
                }
                index.computeIfAbsent(gene, k -> new LinkedHashSet<>()).add(new Measure(value, q, cell));
            }
        }
        pin.check();
        return index;
    }

    private static void find(Map<String,String> opts, Path dir, GwasCatalogTables data,
                             Map<String,Object> manifest, List<String> warnings) throws IOException {
        String kind = required(opts, "kind"), type = required(opts, "class");
        if (!Set.of("cytokine", "checkpoint", "growth factor", "other").contains(type))
            throw new IOException("Choose cytokine, checkpoint, growth factor or other");
        if (!kind.equals("mean") && !kind.equals("deg")) throw new IOException("Choose mean or deg");
        boolean deg = kind.equals("deg");
        var pairs = new LinkedHashSet<Symbols>();
        for (var pair : ItalkCli.readDatabase(data, manifest, warnings)) {
            if (pair.type().equals(type)) pairs.add(new Symbols(pair.ligand(), pair.receptor()));
        }
        var left = measured(opts, "input", deg, manifest);
        var right = opts.containsKey("other") ? measured(opts, "other", deg, manifest) : left;
        String[] header = deg
                ? new String[]{"ligand", "receptor", "cell_from_logFC", "cell_from_q.value", "cell_from",
                        "cell_to_logFC", "cell_to_q.value", "cell_to", "comm_type"}
                : new String[]{"ligand", "receptor", "cell_from_mean_exprs", "cell_from",
                        "cell_to_mean_exprs", "cell_to", "comm_type"};
        long count;
        try (var out = output(dir, "matches.tsv", header)) {
            count = emit(out, pairs, left, right, deg, type, false);
            if (left != right) count += emit(out, pairs, right, left, deg, type, true);
        }
        if (count == 0) warnings.add("No matches. Check exact gene symbols, the interaction class and input filters.");
        manifest.put("kind", kind);
        manifest.put("class", type);
        manifest.put("distinct_class_pairs", pairs.size());
        manifest.put("matches", count);
    }

    private static long emit(VariantScoreAnalysis.TableWriter out, Set<Symbols> pairs,
                             Map<String,Set<Measure>> sender, Map<String,Set<Measure>> receiver,
                             boolean deg, String type, boolean second) throws IOException {
        long count = 0;
        for (var pair : pairs) {
            var from = sender.get(pair.ligand());
            var to = receiver.get(pair.receptor());
            if (from == null || to == null) continue;
            // A swapped tuple already exists precisely when both measures were available in
            // the first orientation. This retains first occurrences without storing the product.
            var previousFrom = receiver.getOrDefault(pair.ligand(), Set.of());
            var previousTo = sender.getOrDefault(pair.receptor(), Set.of());
            for (var a : from) {
                boolean repeated = second && previousFrom.contains(a);
                for (var b : to) {
                    if (repeated && previousTo.contains(b)) continue;
                    if (deg && a.value() == 0.0001 && b.value() == 0.0001) continue;
                    if (deg) out.printRecord(pair.ligand(), pair.receptor(), a.value(), a.q(), a.cell(),
                            b.value(), b.q(), b.cell(), type);
                    else out.printRecord(pair.ligand(), pair.receptor(), a.value(), a.cell(), b.value(), b.cell(), type);
                    count++;
                }
            }
        }
        return count;
    }
}
