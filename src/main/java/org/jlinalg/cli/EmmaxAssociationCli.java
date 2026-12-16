/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.stream.IntStream;
import org.jlinalg.genetics.GctaHardcallGrm.SampleId;
import org.jlinalg.gwas.EmmaxAssociationModel;
import static org.jlinalg.cli.FollowupSupport.*;

final class EmmaxAssociationCli {
    private EmmaxAssociationCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    emmax assoc --tped FILE --tfam FILE --pheno FILE --kinship FILE [--covariates FILE] --out NEW_DIR
                    Fit the beta-07Mar2010 quantitative-trait model. Default --predictor-format hardcall
                    takes diploid PLINK 1/2 allele codes. For expression, use --predictor-format quantitative
                    and four TPED metadata fields followed by one real value per TFAM sample (upstream -Z).
                    Supply headerless FID IID phenotype and optional FID IID design in TFAM order.
                    Supply the intercept in an explicit design. With no design, an intercept is fitted.
                    NA, N and ? indicate missing numeric values. Zero is observed in quantitative mode.
                    0 0 marks a missing hardcall. Missing predictors use the mean among phenotyped samples.
                    Kinship is a headerless square matrix in TFAM order. Inputs may be gzip-compressed.
                    association.tsv contains the effect per unit, standard error, two-sided t P, and status.
                    variance-components.tsv contains the six null-fit values. Singular markers are flagged.
                    """);
            return 0;
        }
        try {
            var opts = options(args, Set.of("tped", "tfam", "pheno", "kinship", "covariates", "predictor-format", "out"));
            return VariantScoreAnalysis.execute("EMMAX", "assoc", opts, out, err, (products, manifest, warnings) -> {
                String format = opts.getOrDefault("predictor-format", "hardcall");
                if (!Set.of("hardcall", "quantitative").contains(format))
                    throw new IOException("Use hardcall or quantitative for --predictor-format");
                Map<String,Path> inputs = new TreeMap<>();
                for (String key : List.of("tped", "tfam", "pheno", "kinship")) inputs.put(key, Path.of(required(opts, key)));
                if (opts.containsKey("covariates")) inputs.put("covariates", Path.of(required(opts, "covariates")));
                Map<String,String> digests = hashes(inputs);
                List<SampleId> ids = EmmaxTped.samples(inputs.get("tfam"));
                double[][] traits = sampleTable(inputs.get("pheno"), ids, true);
                double[][] design;
                if (inputs.containsKey("covariates")) design = sampleTable(inputs.get("covariates"), ids, false);
                else {
                    design = new double[ids.size()][1];
                    for (double[] row : design) row[0] = 1;
                }
                int[] keep = IntStream.range(0, ids.size()).filter(i -> Double.isFinite(traits[i][0])).toArray();
                if (keep.length <= design[0].length + 1)
                    throw new IOException("Too few nonmissing phenotypes for the specified design");
                double[][] kinship = kinship(inputs.get("kinship"), ids.size(), keep);
                double[] observed = Arrays.stream(keep).mapToDouble(i -> traits[i][0]).toArray();
                double[][] x = Arrays.stream(keep).mapToObj(i -> design[i]).toArray(double[][]::new);
                EmmaxAssociationModel model = EmmaxAssociationModel.fit(observed, x, kinship);
                writeFit(products, model.nullFit());
                scan(products, inputs.get("tped"), ids.size(), keep, model, format, manifest, warnings);
                if (!digests.equals(hashes(inputs))) throw new IOException("An input changed during the analysis");
                manifest.put("input_sha256", digests);
                manifest.put("source_profile", "beta-07Mar2010");
                manifest.put("predictor_format", format);
                manifest.put("total_samples", ids.size());
                manifest.put("analyzed_samples", keep.length);
                manifest.put("covariate_columns", design[0].length);
                if (keep.length != ids.size()) warnings.add((ids.size() - keep.length)
                        + " sample(s) with missing phenotype were excluded before genotype means and the null fit.");
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See emmax assoc --help.");
            return 2;
        }
    }

    private static Map<String,String> hashes(Map<String,Path> inputs) throws IOException {
        Map<String,String> digests = new TreeMap<>();
        for (var entry : inputs.entrySet()) digests.put(entry.getKey(), hash(entry.getValue()));
        return digests;
    }

    private static double numeric(String value, Path file, int row) throws IOException {
        try {
            double x = Double.parseDouble(value);
            if (Double.isFinite(x)) return x;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number in " + file.getFileName() + " at row " + row);
    }

    private static double[][] sampleTable(Path file, List<SampleId> ids, boolean phenotype) throws IOException {
        List<double[]> rows = new ArrayList<>();
        int width = phenotype ? 3 : -1;
        try (var reader = textReader(file)) {
            String line;
            while ((line = reader.readLine()) != null) {
                String[] f = line.strip().split("\\s+");
                int i = rows.size();
                if (width < 0) width = f.length;
                if (i >= ids.size() || width < 3 || f.length != width
                        || !ids.get(i).familyId().equals(f[0]) || !ids.get(i).individualId().equals(f[1]))
                    throw new IOException("Check FID, IID, TFAM order and column count in " + file.getFileName() + " at row " + (i + 1));
                double[] values = new double[width - 2];
                for (int j = 2; j < width; j++) {
                    boolean missing = phenotype && (f[j].equals("NA") || f[j].equals("N") || f[j].equals("?"));
                    values[j - 2] = missing ? Double.NaN : numeric(f[j], file, i + 1);
                }
                rows.add(values);
            }
        }
        if (rows.size() != ids.size()) throw new IOException("Sample count differs from TFAM in " + file.getFileName());
        return rows.toArray(double[][]::new);
    }

    private static double[][] kinship(Path file, int count, int[] keep) throws IOException {
        double[][] full = new double[count][count];
        try (var reader = textReader(file)) {
            for (int i = 0; i < count; i++) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Kinship matrix has fewer rows than TFAM samples");
                String[] entries = line.strip().split("\\s+");
                if (entries.length != count) throw new IOException("Kinship width differs from TFAM sample count at row " + (i + 1));
                for (int j = 0; j < count; j++) full[i][j] = numeric(entries[j], file, i + 1);
                for (int j = 0; j < i; j++) if (Math.abs(full[i][j] - full[j][i]) > 1e-6)
                    throw new IOException("Kinship matrix must be symmetric. Compare TFAM rows " + (i + 1) + " and " + (j + 1));
            }
            if (reader.readLine() != null) throw new IOException("Kinship has extra rows after the last TFAM sample");
        }
        if (count == keep.length) return full;
        double[][] subset = new double[keep.length][keep.length];
        for (int i = 0; i < keep.length; i++)
            for (int j = 0; j < keep.length; j++) subset[i][j] = full[keep[i]][keep[j]];
        return subset;
    }

    private static void writeFit(Path output, EmmaxAssociationModel.NullFit f) throws IOException {
        Files.writeString(output.resolve("variance-components.tsv"),
                "reml\tresidual_only_reml\tdelta\tgenetic_variance\tresidual_variance\tpseudo_heritability\n"
                + f.logLikelihood() + "\t" + f.residualOnlyLogLikelihood() + "\t" + f.delta() + "\t"
                + f.geneticVariance() + "\t" + f.residualVariance() + "\t" + f.pseudoHeritability() + "\n");
    }

    private static void scan(Path output, Path tped, int samples, int[] keep, EmmaxAssociationModel model,
                             String format, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int markers = 0, singular = 0, allMissing = 0;
        double[] dosage = new double[keep.length];
        boolean quantitative = format.equals("quantitative");
        try (var input = quantitative ? EmmaxTped.quantitativeMarkers(tped, samples) : EmmaxTped.markers(tped, samples);
             BufferedWriter table = Files.newBufferedWriter(output.resolve("association.tsv"))) {
            table.write("marker\tbeta\tstandard_error\tp_value\tpredictors_observed\tstatus\n");
            while (input.next()) {
                markers++;
                double[] raw = input.values();
                int observed = 0;
                double sum = 0;
                for (int i = 0; i < keep.length; i++) {
                    dosage[i] = raw[keep[i]];
                    if (!Double.isNaN(dosage[i])) { sum += dosage[i]; observed++; }
                }
                if (observed == 0) {
                    allMissing++;
                    table.write(input.markerId() + "\tNaN\tNaN\t1.0\t0\tall-missing\n");
                    continue;
                }
                double mean = sum / observed;
                for (int i = 0; i < dosage.length; i++) if (Double.isNaN(dosage[i])) dosage[i] = mean;
                EmmaxAssociationModel.Test result = model.test(dosage);
                if (!result.estimable()) singular++;
                table.write(input.markerId() + "\t" + result.beta() + "\t" + result.standardError() + "\t"
                        + result.pValue() + "\t" + observed + "\t" + (result.estimable() ? "tested" : "singular") + "\n");
            }
        }
        if (markers == 0) throw new IOException("Supply a TPED file with at least one marker");
        manifest.put("marker_rows", markers);
        manifest.put("tested_rows", markers - singular - allMissing);
        if (singular + allMissing > 0) warnings.add(singular + " singular and " + allMissing
                + " all-missing markers have undefined effects. Their P=1 placeholder carries no association evidence. See status in association.tsv.");
    }
}
