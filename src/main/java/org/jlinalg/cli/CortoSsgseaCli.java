/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.enrichment.CortoSsgsea;
import static org.jlinalg.cli.FollowupSupport.*;

final class CortoSsgseaCli {
    private record Cohort(List<String> genes, List<String> samples, double[][] values) {}

    static int run(Map<String,String> opts, PrintStream output, PrintStream error) throws Exception {
        if (opts.containsKey("alpha") || opts.containsKey("max-rank") || opts.containsKey("missing"))
            throw new IllegalArgumentException("corto-ssgsea accepts --cohort-scale and --min-size. It intersects set members with measured genes.");
        boolean scale = bool(opts, "cohort-scale", true);
        int min = integer(opts, "min-size", 10, 0, Integer.MAX_VALUE);
        int[] exit = {0};
        transaction(opts, "signature-score-corto-ssgsea", (dir, manifest) -> {
            List<String> warnings = new ArrayList<>();
            try {
                Path matrixFile = Path.of(required(opts, "matrix"));
                Path gmtFile = Path.of(required(opts, "gene-sets"));
                Cohort mat = readMatrix(matrixFile);
                Map<String,List<String>> sets = SignatureScoreCli.readSets(gmtFile, true);
                manifest.put("scope", "Unweighted corto::ssgsea / arena with a named group list");
                manifest.put("numeric_profile", "x86 R 64-bit-significand cohort centering and scalar sum of squares");
                manifest.put("source_editions", List.of("1.2.2","1.2.4"));
                manifest.put("cohort_scale", scale);
                manifest.put("min_size", min);
                manifest.put("features", mat.genes.size());
                manifest.put("samples", mat.samples.size());
                Map<String,int[]> matched = matchSets(sets, mat.genes, min, dir, warnings);
                if (matched.isEmpty())
                    throw new IOException("No signature survives the unique measured-gene minimum; corto::arena cannot score an empty list. See coverage.tsv and unmatched.tsv.");
                if (mat.values.length == 0 || mat.genes.size() < 2 || (scale && mat.values.length == 1))
                    throw new IOException("Original corto matrix dimensions do not yield a score here. Supply at least two genes and one sample. A single sample requires --cohort-scale false.");
                if (scale) CortoSsgsea.scaleCohort(mat.values);
                manifest.put("original_sample_axis", scale ? "Unnamed after R row scaling; TSV sample_id restored by input order." : "Named from the input sample axis.");
                manifest.put("retained_signatures", new ArrayList<>(matched.keySet()));
                long missing = 0;
                for (double[] sample : mat.values) for (double v : sample) if (Double.isNaN(v)) missing++;
                manifest.put("missing_ranks", missing);
                if (missing > 0) warnings.add(missing + " sample–gene entries have missing ranks after preprocessing. Their score contributions are zero; matched group sizes include these genes.");
                try (var writer = Files.newBufferedWriter(dir.resolve("scores.tmp"))) {
                    var header = new ArrayList<>(List.of("sample_id")); header.addAll(matched.keySet()); row(writer,header.toArray(String[]::new));
                    for (int i = 0; i < mat.values.length; i++) {
                        var rank = CortoSsgsea.normalScores(mat.values[i]);
                        var fields = new ArrayList<>(List.of(mat.samples.get(i)));
                        for (int[] ix : matched.values()) fields.add(Double.toString(CortoSsgsea.score(rank, ix)));
                        row(writer,fields.toArray(String[]::new));
                    }
                }
                if (!Map.of("matrix", hash(matrixFile), "gene-sets", hash(gmtFile)).equals(manifest.get("input_sha256")))
                    throw new IOException("An input changed during scoring. Use stable expression and GMT files.");
                Files.move(dir.resolve("scores.tmp"), dir.resolve("scores.tsv"));
                manifest.put("analysis_status", warnings.isEmpty() ? "completed" : "completed-with-warnings");
            } catch (IOException | IllegalArgumentException e) {
                Files.deleteIfExists(dir.resolve("scores.tmp"));
                warnings.add("ERROR. " + e.getMessage() + " Correct the input or options and rerun in a new output directory.");
                manifest.put("analysis_status", "failed");
                exit[0] = 2;
            }
            if (!warnings.isEmpty()) {
                String text = "# corto signature score warnings\n\n" + String.join("\n", warnings) + "\n";
                Files.writeString(dir.resolve("WARNINGS.md"), text); error.print(text);
            }
        });
        if (exit[0] == 0) output.println("Signature scores written to " + opts.get("out"));
        return exit[0];
    }

    private static Cohort readMatrix(Path path) throws IOException {
        try (var reader = textReader(path)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Empty expression matrix.");
            List<String> h = DelimitedData.parse(first, '\t', 1, path);
            if (h.size() < 2 || !h.get(0).equals("sample_id")) throw new IOException("Use a sample_id column followed by measured gene columns.");
            List<String> genes = new ArrayList<>(h.subList(1, h.size()));
            if (genes.stream().anyMatch(String::isBlank)) throw new IOException("Blank measured gene identifier.");
            List<String> samples = new ArrayList<>();
            List<double[]> values = new ArrayList<>();
            String line;
            while ((line = reader.readLine()) != null) {
                int number = samples.size() + 2;
                List<String> fields = DelimitedData.parse(line, '\t', number, path);
                if (fields.size() != h.size() || fields.get(0).isBlank()) throw new IOException("Invalid sample ID or matrix row width at line " + number);
                double[] sample = new double[genes.size()];
                for (int i = 0; i < sample.length; i++) {
                    String v = fields.get(i+1).trim();
                    try {
                        sample[i] = switch (v) {
                            case "", "NA", "NaN" -> Double.NaN;
                            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
                            case "-Inf" -> Double.NEGATIVE_INFINITY;
                            default -> Double.parseDouble(v);
                        };
                    } catch (NumberFormatException e) {
                        throw new IOException("Nonnumeric expression at line " + number + " for " + genes.get(i) + ": " + v);
                    }
                }
                samples.add(fields.get(0)); values.add(sample);
            }
            return new Cohort(genes, samples, values.toArray(double[][]::new));
        }
    }

    private static Map<String,int[]> matchSets(Map<String,List<String>> sets, List<String> geneIds, int min,
                                               Path dir, List<String> warnings) throws IOException {
        Map<String,List<Integer>> matrixRows = new LinkedHashMap<>();
        for (int i = 0; i < geneIds.size(); i++) matrixRows.computeIfAbsent(geneIds.get(i), k -> new ArrayList<>()).add(i);
        Map<String,int[]> matched = new LinkedHashMap<>();
        int absent = 0, repeated = 0, dropped = 0;
        try (var coverage = Files.newBufferedWriter(dir.resolve("coverage.tsv"));
             var unmatched = Files.newBufferedWriter(dir.resolve("unmatched.tsv"))) {
            row(coverage,new String[]{"signature","input_members","unique_members","matched_unique","matched_feature_rows","unmatched_unique","status"});
            row(unmatched,new String[]{"signature","unmatched_gene_id"});
            for (var item : sets.entrySet()) {
                Set<String> unique = new LinkedHashSet<>(item.getValue());
                List<Integer> rows = new ArrayList<>();
                int shared = 0;
                for (String gene : unique) {
                    List<Integer> positions = matrixRows.get(gene);
                    if (positions == null) row(unmatched,new String[]{item.getKey(),gene});
                    else { shared++; rows.addAll(positions); }
                }
                int missing = unique.size() - shared;
                absent += missing;
                repeated += item.getValue().size() - unique.size();
                boolean keep = shared >= min;
                if (keep) matched.put(item.getKey(), rows.stream().mapToInt(Integer::intValue).sorted().toArray());
                else dropped++;
                if (keep && shared == 0) warnings.add("Signature " + item.getKey() + " has zero matched genes. With --min-size 0 its scores are NaN, as in corto.");
                row(coverage, new String[]{item.getKey(),Integer.toString(item.getValue().size()),Integer.toString(unique.size()),
                        Integer.toString(shared),Integer.toString(rows.size()),Integer.toString(missing),keep ? "retained" : "below_min_size"});
            }
        }
        if (absent > 0) warnings.add(absent + " unmatched signature–gene pairs were omitted; see unmatched.tsv.");
        if (repeated > 0) warnings.add(repeated + " repeated signature members were collapsed by the gene intersection.");
        if (dropped > 0) warnings.add(dropped + " signatures fell below --min-size; see coverage.tsv.");
        return matched;
    }

    private CortoSsgseaCli() {}
}
