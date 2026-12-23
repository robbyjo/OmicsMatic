/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import org.jlinalg.genetics.RegenieTables;
import org.jlinalg.genetics.RegenieTables.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.RegenieToolsCli.names;
import static org.jlinalg.cli.RegenieToolsCli.strings;

/** Bind a single quantitative or binary trait and its predictions to exact PLINK sample pairs. */
record RegenieQtData(int[] indices, double[] y, List<double[]> covariates,
                     Map<Integer, double[]> predictions, boolean rint) {
    private static final Set<String> BASE = Set.of("method", "phenotype-columns", "allele-order",
            "genotypes", "min-mac", "out");
    private static final Set<String> DIRECT = Set.of("loco", "phenotypes", "covariates",
            "covariate-columns", "categorical", "rint");

    static boolean binary(Map<String,String> o) {
        return "bt-java".equals(o.get("method")) || "bt-burden-java".equals(o.get("method"));
    }

    static RegenieQtData read(Map<String,String> o, RegenieInputs.Genotypes bed, Path dir,
                              Map<Path,String> hashes, List<String> warnings) throws Exception {
        boolean binary = binary(o);
        String type = binary ? "binary" : "quantitative";
        Set<String> correction = Set.of("correction", "p-threshold", "firth-se", "approx-carriers");
        boolean sealed = o.containsKey("model");
        var extra = sealed ? Set.of("model", "genome-build") : DIRECT;
        for (String key : o.keySet()) {
            if (binary && (correction.contains(key) || !sealed && key.equals("binary-coding"))) continue;
            if (binary && key.equals("rint") || !BASE.contains(key) && !extra.contains(key))
                throw new IOException("--" + key + " does not apply to this " + o.get("method") + " input mode");
        }
        String trait = required(o, "phenotype-columns");
        if (names(trait).size() != 1) throw new IOException("Choose one " + type + " phenotype");
        if (sealed) {
            if (!Set.of("b37", "b38").contains(required(o, "genome-build")))
                throw new IOException("Specify the fit's genome build b37 or b38");
            Path fit = Files.createDirectory(dir.resolve("fit"));
            try {
                var model = RegenieToolsCli.loadModel(o, fit, hashes);
                if (!type.equals(model.get("trait"))
                        || !strings(model.get("phenotype_columns")).equals(List.of(trait)))
                    throw new IOException("Require a single-trait " + type + " model matching --phenotype-columns");
                var cov = strings(model.get("covariate_columns"));
                var files = new HashSet<>(List.of("phenotypes.tsv", "predictions.list", "predictions/p0.loco"));
                if (!cov.isEmpty()) files.add("covariates.tsv");
                if (!files.equals(((Map<?,?>)model.get("files_sha256")).keySet())
                        || !Files.readAllLines(fit.resolve("predictions.list"))
                            .equals(List.of(trait + " predictions/p0.loco")))
                    throw new IOException("Sealed file set or prediction list differs from the fitted phenotype");
                return align(bed, trait, fit.resolve("phenotypes.tsv"), fit.resolve("covariates.tsv"),
                        cov, strings(model.get("categorical")), fit.resolve("predictions/p0.loco"),
                        (boolean)model.get("rint"), kind(binary, String.valueOf(model.get("binary_coding"))), warnings);
            } finally {
                removeTree(fit);
            }
        }
        if (o.containsKey("covariates") != o.containsKey("covariate-columns")
                || o.containsKey("categorical") && !o.containsKey("covariates"))
            throw new IOException("Supply --covariates and --covariate-columns together before --categorical");
        var cov = o.containsKey("covariates") ? names(o.get("covariate-columns")) : List.<String>of();
        warnings.add("EXTERNAL LOCO. Confirm the trait, assembly, covariates, sample pairs, preprocessing and "
                + "step-1 prediction scale match this analysis. Use --model for a sealed fit.");
        return align(bed, trait, pin(o, "phenotypes", hashes), cov.isEmpty() ? null : pin(o, "covariates", hashes),
                cov, o.containsKey("categorical") ? names(o.get("categorical")) : List.of(),
                pin(o, "loco", hashes), bool(o, "rint", false),
                kind(binary, o.getOrDefault("binary-coding", "0/1")), warnings);
    }

    private static Kind kind(boolean binary, String coding) throws IOException {
        if (!binary) return Kind.QUANTITATIVE;
        return switch (coding) {
            case "0/1" -> Kind.BINARY_ZERO_ONE;
            case "1/2" -> Kind.BINARY_ONE_TWO;
            default -> throw new IOException("Specify --binary-coding 0/1 or 1/2");
        };
    }

    private static Path pin(Map<String,String> o, String name, Map<Path,String> hashes) throws IOException {
        var file = AnalysisFileSupport.input(o, name);
        hashes.put(file.path(), file.sha256());
        return file.path();
    }

    private static Map<String,Row> index(Table table) {
        var rows = new HashMap<String,Row>();
        for (Row row : table.rows()) rows.put(row.sample().upstreamKey(), row);
        return rows;
    }

    private static RegenieQtData align(RegenieInputs.Genotypes bed, String trait, Path phenotype,
            Path covariates, List<String> columns, List<String> categorical, Path loco, boolean rint, Kind kind,
            List<String> warnings) throws IOException {
        if (!columns.containsAll(categorical) || new HashSet<>(categorical).size() != categorical.size())
            throw new IOException("Select unique categorical covariates from the fitted columns");
        var y = index(RegenieTables.read(phenotype, List.of(trait), Set.of(), kind));
        var x = columns.isEmpty() ? Map.<String,Row>of()
                : index(RegenieTables.read(covariates, columns, Set.copyOf(categorical), Kind.COVARIATES));
        var keys = new ArrayList<String>();
        var selected = new ArrayList<Row>();
        int total = bed.sampleKeys().size();
        double[] values = new double[total];
        int[] indices = new int[total];
        int missingY = 0, missingX = 0;
        try (var fam = Files.newBufferedReader(bed.files().get(2))) {
            for (int i = 0; i < total; i++) {
                String key = bed.sampleKeys().get(i);
                String[] pair = fam.readLine().strip().split("\\s+", 3);
                Sample id = new Sample(pair[0], pair[1]);
                Row ph = y.remove(key), cv = x.get(key);
                if (!id.upstreamKey().equals(key) || ph != null && !id.equals(ph.sample())
                        || cv != null && !id.equals(cv.sample()))
                    throw new IOException("Ambiguous FID_IID across FAM and tables at row " + (i+1));
                if (ph == null || ph.cells().get(0).equals("NA")) { missingY++; continue; }
                if (!columns.isEmpty()) {
                    if (cv == null || cv.cells().contains("NA")) { missingX++; continue; }
                    selected.add(cv);
                }
                values[keys.size()] = Double.parseDouble(ph.cells().get(0)) - (kind == Kind.BINARY_ONE_TWO ? 1 : 0);
                indices[keys.size()] = i;
                keys.add(key);
            }
        }
        if (missingY + missingX + y.size() > 0)
            warnings.add("SAMPLE EXCLUSIONS. Missing phenotype=" + missingY + ", then incomplete covariates="
                    + missingX + ", phenotype rows outside FAM=" + y.size() + ". Verify the retained cohort.");
        int n = keys.size();
        if (n < 3) throw new IOException("Require at least three complete samples");
        var design = new ArrayList<double[]>();
        for (int j = 0; j < columns.size(); j++) {
            if (categorical.contains(columns.get(j))) {
                var levels = new TreeSet<String>();
                for (Row row : selected) levels.add(row.cells().get(j));
                if (levels.size() < 2 || levels.size() > 32)
                    throw new IOException("Require 2 to 32 observed levels for " + columns.get(j));
                levels.pollFirst(); // intercept supplies the reference group
                for (String level : levels) {
                    double[] dummy = new double[n];
                    for (int i = 0; i < n; i++)
                        if (selected.get(i).cells().get(j).equals(level)) dummy[i] = 1;
                    design.add(dummy);
                }
            } else {
                double[] column = new double[n];
                for (int i = 0; i < n; i++) column[i] = Double.parseDouble(selected.get(i).cells().get(j));
                design.add(column);
            }
        }
        return new RegenieQtData(Arrays.copyOf(indices, n), Arrays.copyOf(values, n), design,
                RegenieLoco.read(loco, keys), rint);
    }
}
