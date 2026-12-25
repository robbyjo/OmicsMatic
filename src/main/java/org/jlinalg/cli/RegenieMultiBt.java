/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Per-phenotype logistic state for a shared autosomal BED scan. */
final class RegenieMultiBt {
    private final RegenieBt model;
    private final RegenieMultiData.Trait trait;
    private final Map<String,Object> details;
    private final double[] genotype;
    private final Missing missing;

    // Step1_Models.cpp get_wvec uses weight 1 for masked union rows in
    // Step2_Models.cpp's multi-column Firth information. Their response
    // contributions remain zero. The single-marker approximation uses
    // a different, explicitly masked vector for the last fit.
    static final class Missing {
        private final List<double[]> columns;
        private final int[] absent;
        private final double[][] gram;
        private double[] marker;

        Missing(RegenieMultiData data, int[] observed) {
            columns = data.basis();
            int p = columns.size();
            absent = new int[data.indices().length - observed.length];
            gram = new double[p + 1][p + 1];
            int k = 0;
            for (int i = 0; i < data.indices().length; i++) {
                if (k < observed.length && observed[k] == i) {
                    k++;
                    continue;
                }
                absent[i-k] = i;
                for (int j = 0; j < p; j++)
                    for (int h = 0; h <= j; h++)
                        gram[j][h] += columns.get(j)[i] * columns.get(h)[i];
            }
        }

        double[][] covariates() { return gram; }

        double[][] withMarker(boolean flip) {
            int p = columns.size();
            Arrays.fill(gram[p], 0);
            for (int i : absent) {
                double value = flip ? 2 - marker[i] : marker[i];
                for (int j = 0; j < p; j++) gram[p][j] += value * columns.get(j)[i];
                gram[p][p] += value * value;
            }
            return gram;
        }
    }

    RegenieMultiBt(Map<String,String> options, RegenieMultiData data, RegenieMultiData.Trait trait,
                   Map<String,Object> details, List<String> warnings) throws IOException {
        this.trait = trait;
        this.details = details;
        int n = trait.observed().length;
        genotype = new double[n];
        missing = n == data.indices().length || "none".equals(options.getOrDefault("correction", "none"))
                ? null : new Missing(data, trait.observed());
        // The common basis spans the covariate design. The logistic model forms
        // its weighted information matrix only on the observed phenotype rows.
        List<double[]> design = data.basis();
        if (n != data.indices().length) {
            design = new ArrayList<>();
            for (double[] column : data.basis()) {
                double[] observed = new double[n];
                for (int i = 0; i < n; i++) observed[i] = column[trait.observed()[i]];
                design.add(observed);
            }
        }
        var notices = new ArrayList<String>();
        try {
            model = new RegenieBt(options, trait.y(), design, details, notices);
        } catch (IOException e) {
            throw new IOException(trait.name() + ": " + e.getMessage(), e);
        }
        for (String notice : notices) if (!warnings.contains(notice)) warnings.add(notice);
        details.put("samples", n);
    }

    RegenieBt.Result test(int chr, double[] offset, double[] union, long mac, boolean flip, boolean sparse)
            throws IOException {
        // Flipping and approximate Firth both modify the working vector.
        // Copy even when this trait has all the samples.
        for (int i = 0; i < genotype.length; i++) genotype[i] = union[trait.observed()[i]];
        try {
            if (missing != null) missing.marker = union;
            return model.test(chr, offset, genotype, mac, flip, sparse, missing);
        } catch (IOException e) {
            throw new IOException("Check logistic fit for " + trait.name() + " on chromosome " + chr
                    + ". " + e.getMessage(), e);
        }
    }

    void finish(VariantScoreAnalysis.TableWriter counts, long tested, long excluded, List<String> warnings)
            throws IOException {
        var notices = new ArrayList<String>();
        model.finish(details, notices);
        for (String notice : notices) warnings.add(trait.name() + ": " + notice);
        counts.printRecord(trait.name(), genotype.length, details.get("cases"), details.get("controls"),
                tested, excluded, details.get("firth_corrected"), details.get("firth_failed"));
    }
}
