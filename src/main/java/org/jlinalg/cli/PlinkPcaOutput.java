/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import org.jlinalg.genetics.GeneticPrincipalComponents;

/** Native PCA reports in original sample and marker order, with separate projection coefficients. */
final class PlinkPcaOutput {
    private PlinkPcaOutput() { }

    static void write(Path out, PlinkPcaInputs.Prepared p, GeneticPrincipalComponents.Model model,
                      String profile, GeneticPrincipalComponents.Projection projected) throws IOException {
        boolean plink1 = switch (profile) {
            case "plink1" -> true;
            case "plink2" -> false;
            default -> throw new IOException("Choose plink1 or plink2 for the PCA weight convention");
        };
        if (model.basisSamples().size() != p.basis().size() || model.markers().size() != p.panel().size())
            throw new IOException("PCA model dimensions differ from the admitted sample or marker panel");

        int k = model.options().components();
        double[] spectrum = model.spectrum();
        try (var values = table(out, "eigenvalues.tsv", "component\teigenvalue", 0);
             var all = table(out, "spectrum.tsv", "component\teigenvalue\tretained", 0)) {
            for (int c = 0; c < spectrum.length; c++) {
                String row = (c + 1) + "\t" + spectrum[c];
                if (c < k) values.write(row + "\n");
                all.write(row + "\t" + (c < k) + "\n");
            }
        }
        fitted(out, p, model, k);
        weights(out, p, model, spectrum, plink1, k);
        if (projected != null) projections(out, projected, model.markers().size(), k);
    }

    private static void fitted(Path out, PlinkPcaInputs.Prepared p, GeneticPrincipalComponents.Model model,
                               int k) throws IOException {
        double[][] coords = model.fittedCoordinates();
        try (var writer = table(out, "eigenvectors.tsv", "fid\tiid", k)) {
            int i = 0;
            for (var sample : p.bed().samples().values()) {
                if (!p.basis().contains(sample.staged())) continue;
                var id = model.basisSamples().get(i);
                if (!sample.original().fid().equals(id.familyId()) || !sample.original().iid().equals(id.individualId()))
                    throw new IOException("PCA fitted sample order differs from FAM at fitted row " + (i + 1));
                writer.write(id.familyId() + "\t" + id.individualId());
                components(writer, coords[i++], 1, false);
            }
            if (i != coords.length) throw new IOException("Incomplete PCA fitted sample mapping");
        }
    }

    private static void weights(Path out, PlinkPcaInputs.Prepared p, GeneticPrincipalComponents.Model model,
                                double[] spectrum, boolean plink1, int k) throws IOException {
        var byOriginal = new HashMap<String, PlinkQcInputs.Variant>();
        for (String staged : p.panel()) {
            var variant = p.bed().variants().get(staged);
            byOriginal.put(variant.original(), variant);
        }
        int m = model.markers().size();
        double[][] projection = model.projectionWeights();
        double[] frequencies = model.frequencies();
        double[] variantWeights = new double[k];
        String header = "variant\tupstream_variant\tchromosome\tallele_order_convention"
                + "\tfirst_allele\tsecond_allele\tcounted_allele";
        String nativeHeader = "variant\tchromosome\tcounted_allele\tother_allele\tfrequency\treference_called";
        try (var weights = table(out, "variant-weights.tsv", header, k);
             var linear = table(out, "projection-weights.tsv", nativeHeader, k)) {
            int previous = -1;
            for (int i = 0; i < m; i++) {
                var marker = model.markers().get(i);
                var v = byOriginal.get(marker.id());
                if (v == null || v.ordinal() <= previous || !v.a1().equals(marker.countedAllele())
                        || !v.a2().equals(marker.otherAllele()))
                    throw new IOException("PCA marker identity, order or allele mismatch at " + marker.id());
                previous = v.ordinal();
                var calls = p.calls().get(v.staged());
                if (frequencies[i] != calls.frequency())
                    throw new IOException("PCA frequency differs from the declared reference at " + marker.id());
                linear.write(v.original() + "\t" + v.chromosome() + "\t" + v.a1() + "\t" + v.a2()
                        + "\t" + frequencies[i] + "\t" + calls.referenceCalled());
                components(linear, projection[i], 1, false);

                // Native projection is Z*v/(M*lambda). PLINK1 reports Z*v/sqrt(lambda).
                // PLINK2 reports the two opposite half-weights, beginning with BIM A2 (REF).
                for (int c = 0; c < k; c++) variantWeights[c] = projection[i][c] * m * Math.sqrt(spectrum[c]);
                String prefix = v.original() + "\t" + v.staged() + "\t" + v.chromosome() + "\t";
                if (plink1) {
                    weights.write(prefix + "PLINK1_A1_A2\t" + v.a1() + "\t" + v.a2() + "\t" + v.a1());
                    components(weights, variantWeights, 1, false);
                } else {
                    prefix += "PLINK2_REF_ALT\t" + v.a2() + "\t" + v.a1() + "\t";
                    weights.write(prefix + v.a2());
                    components(weights, variantWeights, 0.5, false);
                    weights.write(prefix + v.a1());
                    components(weights, variantWeights, -0.5, false);
                }
            }
        }
    }

    private static void projections(Path out, GeneticPrincipalComponents.Projection projected,
                                    int m, int k) throws IOException {
        double[][] coords = projected.coordinates();
        int[] observed = projected.observedVariants();
        String header = "fid\tiid\tobserved_variants\tmissing_variants\tstatus";
        try (var writer = table(out, "projected.tsv", header, k)) {
            for (int i = 0; i < coords.length; i++) {
                var id = projected.samples().get(i);
                writer.write(id.familyId() + "\t" + id.individualId() + "\t" + observed[i] + "\t"
                        + (m - observed[i]) + "\t" + projected.statuses().get(i));
                components(writer, coords[i], 1, observed[i] == 0);
            }
        }
    }

    private static BufferedWriter table(Path out, String file, String fields, int k) throws IOException {
        var writer = Files.newBufferedWriter(out.resolve(file), StandardOpenOption.CREATE_NEW);
        try {
            writer.write(fields);
            for (int c = 1; c <= k; c++) writer.write("\tPC" + c);
            writer.write('\n');
            return writer;
        } catch (IOException failure) {
            try { writer.close(); } catch (IOException close) { failure.addSuppressed(close); }
            throw failure;
        }
    }

    private static void components(BufferedWriter writer, double[] row, double scale, boolean missing)
            throws IOException {
        for (double value : row) {
            double scaled = scale * value;
            if (!missing && !Double.isFinite(scaled))
                throw new IOException("Nonfinite PCA output. Check the marker panel and retained spectrum.");
            writer.write('\t');
            writer.write(missing ? "NA" : Double.toString(scaled));
        }
        writer.write('\n');
    }
}
