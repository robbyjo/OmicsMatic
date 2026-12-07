/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPInputStream;

/** Preparation of an explicitly labelled single-cell reference and processing of reported cell abundances. */
final class CibersortxNative {
    private CibersortxNative() {}

    static final String HELP = """
        prepare-reference --expression GENES_BY_CELLS.tsv[.gz] --labels METADATA.tsv
            [--cell-column cell] [--label-column phenotype] [--classes MAP.tsv] [--gene-id literal|after-pipe] --out NEW
        summarize-fractions --fractions RESULTS.tsv|.csv [--mode relative|absolute] [--p-below NUMBER]
            [--groups GROUPS.tsv] [--contrasts CONTRASTS.tsv] [--omnibus true|false] [--adjust-by cell-type|contrast] --out NEW
        Class map columns: source, phenotype. Group map: mixture, group. Contrast columns: first, second, alternative
        (less, greater, two.sided). Each supplied contrast compares first against second within each cell type.
        """;

    static Set<String> options(String op) {
        return switch (op) {
            case "prepare-reference" -> Set.of("expression","labels","cell-column","label-column","classes","gene-id");
            case "summarize-fractions" -> Set.of("fractions","p-below","mode","groups","contrasts","omnibus","adjust-by");
            default -> Set.of();
        };
    }

    static Set<String> inputs(String op) {
        return switch (op) {
            case "prepare-reference" -> Set.of("expression","labels","classes");
            case "summarize-fractions" -> Set.of("fractions","groups","contrasts");
            default -> Set.of();
        };
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path out) throws IOException {
        return switch (op) {
            case "prepare-reference" -> prepare(opts, out);
            case "summarize-fractions" -> CibersortxNativeFractions.summarize(opts, out);
            default -> throw new IOException("Unknown native CIBERSORTx operation: " + op);
        };
    }

    static Path required(Map<String,String> opts, String key) throws IOException {
        String path = opts.get(key);
        if (path == null || path.isBlank()) throw new IOException("Supply --" + key);
        return Path.of(path);
    }

    static BufferedReader reader(Path path) throws IOException {
        InputStream in = Files.newInputStream(path);
        try {
            if (path.getFileName().toString().endsWith(".gz")) in = new GZIPInputStream(in, 65536);
            return new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8), 65536);
        } catch (IOException e) {
            in.close();
            throw e;
        }
    }

    static LinkedHashMap<String,String> mapping(Path path, String key, String value) throws IOException {
        DelimitedData table = DelimitedData.read(path);
        int i = table.column(key);
        int j = table.column(value);
        LinkedHashMap<String,String> result = new LinkedHashMap<>();
        for (String[] row : table.rows()) {
            if (row[i].isBlank() || result.putIfAbsent(row[i], row[j]) != null)
                throw new IOException("Missing or duplicate " + key + " in " + path);
        }
        return result;
    }

    static void row(BufferedWriter writer, Object... fields) throws IOException {
        for (int i = 0; i < fields.length; i++) {
            if (i != 0) writer.write('\t');
            String value = fields[i].toString();
            if (value.indexOf('\t') >= 0 || value.indexOf('\n') >= 0 || value.indexOf('\r') >= 0)
                throw new IOException("A field contains a tab or newline: " + value);
            writer.write(value);
        }
        writer.write('\n');
    }

    static double nonnegative(String raw, String field) throws IOException {
        try {
            double v = Double.parseDouble(raw);
            if (Double.isFinite(v) && v >= 0) return v;
        } catch (NumberFormatException ignored) {
            // Use the input field in the diagnostic below.
        }
        throw new IOException("Expected a finite nonnegative " + field + ", found '" + raw + "'");
    }

    private static Map<String,Object> prepare(Map<String,String> opts, Path out) throws IOException {
        Path expression = required(opts, "expression");
        var labels = mapping(required(opts, "labels"), opts.getOrDefault("cell-column","cell"),
                opts.getOrDefault("label-column","phenotype"));
        var classes = opts.containsKey("classes") ? mapping(Path.of(opts.get("classes")), "source", "phenotype") : null;
        String geneMode = opts.getOrDefault("gene-id", "literal");
        if (!Set.of("literal","after-pipe").contains(geneMode)) throw new IOException("Use --gene-id literal or after-pipe");
        var warnings = new java.util.ArrayList<String>();
        var phenotypeCounts = new LinkedHashMap<String,Integer>();
        Set<String> genes = new HashSet<>();
        int nGenes = 0, duplicates = 0;
        try (var input = reader(expression);
             var ref = Files.newBufferedWriter(out.resolve("reference.tsv"));
             var cellAudit = Files.newBufferedWriter(out.resolve("cells.tsv"));
             var groupAudit = Files.newBufferedWriter(out.resolve("phenotypes.tsv"))) {
            String first = input.readLine();
            if (first == null) throw new IOException("Empty expression matrix");
            String[] header = first.split("\\t",-1);
            if (header.length < 2) throw new IOException("Expected tab-delimited genes by cells");
            var seen = new HashSet<String>();
            String[] phenotypes = new String[header.length];
            String[] reason = new String[header.length];
            double[] sums = new double[header.length];
            int retained = 0;
            ref.write("GeneSymbol");
            for (int j = 1; j < header.length; j++) {
                String cell = header[j];
                if (cell.isBlank() || !seen.add(cell)) throw new IOException("Missing or duplicate expression cell ID: " + cell);
                if (!labels.containsKey(cell)) throw new IOException("Expression cell missing from metadata: " + cell);
                String source = labels.get(cell);
                String phenotype = source.isBlank() || classes == null ? source : classes.get(source);
                if (phenotype == null || phenotype.isBlank()) {
                    reason[j] = source.isBlank() ? "unlabelled" : "excluded_by_class_map";
                    continue;
                }
                phenotypes[j] = phenotype;
                reason[j] = "included";
                phenotypeCounts.merge(phenotype, 1, Integer::sum);
                ref.write('\t'); ref.write(phenotype); retained++;
            }
            ref.write('\n');
            if (retained == 0) throw new IOException("No expression cells have a selected phenotype");
            for (String line; (line = input.readLine()) != null;) {
                String[] fields = line.split("\\t", -1);
                if (fields.length != header.length) throw new IOException("Incorrect expression width at gene row " + (nGenes+1));
                String gene = fields[0];
                if (geneMode.equals("after-pipe")) {
                    int bar = gene.lastIndexOf('|');
                    if (bar < 0) throw new IOException("Gene ID lacks the requested pipe delimiter: " + gene);
                    gene = gene.substring(bar+1);
                }
                if (gene.isBlank()) throw new IOException("Empty expression gene name at row " + (nGenes + 1));
                if (!genes.add(gene)) duplicates++;
                nGenes++; ref.write(gene);
                for (int j = 1; j < fields.length; j++) {
                    if (phenotypes[j] == null) continue;
                    sums[j] += nonnegative(fields[j], "expression for " + gene);
                    ref.write('\t'); ref.write(fields[j]);
                }
                ref.write('\n');
            }
            if (nGenes == 0) throw new IOException("Expression input contains no gene rows");
            row(cellAudit, "cell","source","phenotype","status","expression_sum");
            for (int j = 1; j < header.length; j++) {
                if (phenotypes[j] != null && !(sums[j] > 0 && Double.isFinite(sums[j])))
                    throw new IOException("Selected cell has a zero or nonfinite expression total: " + header[j]);
                row(cellAudit, header[j], labels.get(header[j]), phenotypes[j] == null ? "" : phenotypes[j],
                        reason[j], phenotypes[j] == null ? "NA" : sums[j]);
            }
            row(groupAudit,"phenotype","cells");
            for (var e : phenotypeCounts.entrySet()) {
                row(groupAudit,e.getKey(),e.getValue());
                if (e.getValue() < 3) warnings.add("Fewer than three cells in phenotype " + e.getKey() + ": " + e.getValue());
                if (e.getKey().contains(".")) warnings.add("Period in phenotype " + e.getKey()
                        + ": upstream may strip its suffix during signature creation.");
            }
            if (duplicates > 0) warnings.add("Repeated gene symbols retained in source order: " + duplicates
                    + ". CIBERSORTx can append numeric identifiers to redundant symbols.");
            if (labels.size() > seen.size()) warnings.add("Metadata cells absent from expression: " + (labels.size()-seen.size()));
            if (retained < seen.size()) warnings.add("Cells excluded using supplied phenotypes: " + (seen.size()-retained));
            return Map.of("genes", nGenes, "duplicate_gene_rows", duplicates, "input_cells",seen.size(),
                    "retained_cells",retained,"phenotype_counts",phenotypeCounts,"warnings",warnings);
        }
    }
}
