/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.jlinalg.xwas.LdscHeritability;
import org.jlinalg.xwas.LdscLiability;

/** Model admission is per trait. Only the successful fits have estimate and delete rows. */
final class LdscH2Report {
    private final TableWriter traits, estimates, deletes, variants;
    private final List<String> warnings;
    int ok, skipped, failed;

    LdscH2Report(TableWriter traits, TableWriter estimates, TableWriter deletes, TableWriter variants,
                 List<String> warnings) {
        this.traits = traits;
        this.estimates = estimates;
        this.deletes = deletes;
        this.variants = variants;
        this.warnings = warnings;
    }

    void reject(String id, boolean missing, String reason) throws IOException {
        String status = missing ? "SKIP3" : "FAIL2";
        if (missing) skipped++; else failed++;
        warnings.add(status + ". " + id + ". " + reason);
        traits.printRecord(id, status, "NA", "NA", "NA", "NA", "NA", "NA", reason);
    }

    private static Object value(Double x) { return x == null ? "NA" : x; }

    private static LdscLiability scale(List<String> prevalence) throws IOException {
        if (prevalence == null || prevalence.equals(List.of("NA", "NA"))) return LdscLiability.quantitative();
        return LdscLiability.binary(LdscBatchPlan.finite(prevalence.get(0), "sample_prevalence"),
                                    LdscBatchPlan.finite(prevalence.get(1), "population_prevalence"));
    }

    void fit(String id, LdscBatchTables.Trait data, LdscH2Reference reference,
             LdscH2Batch.Model model, List<String> prevalence, double nFactor, TableWriter sizes) throws IOException {
        var ref = reference.panel();
        int size = ref.snps().length;
        int joined = 0, kept = 0;
        for (int i = 0; i < size; i++) {
            if (data.alleles()[i] == 0) continue;
            double z = data.z()[i], chisq = z * z;
            if (!Double.isFinite(chisq) || chisq == 0 && z != 0) {
                reject(id, false, "Z squared exceeds numeric range at " + ref.snps()[i]);
                return;
            }
            joined++;
            if (model.max() == null || chisq < model.max()) kept++;
        }
        double[] y = new double[kept], ld = new double[kept], w = new double[kept], n = new double[kept];
        int row = 0, first = 0;
        for (int i = 0; i < size; i++) {
            boolean present = data.alleles()[i] != 0;
            double chisq = data.z()[i] * data.z()[i];
            boolean use = present && (model.max() == null || chisq < model.max());
            boolean stage1 = use && (model.step() == null || chisq < model.step());
            if (variants != null) variants.printRecord(id, ref.snps()[i],
                    !present ? "ABSENT" : use ? "RETAINED" : "CHISQ_MAX", present ? chisq : "NA", stage1);
            if (!use) continue;
            if (stage1) first++;
            y[row] = chisq;
            ld[row] = ref.ld()[i];
            w[row] = ref.weights()[i];
            n[row++] = data.n()[i];
        }
        // estimate_h2 caps the block count before the global chi-square filter.
        int blocks = Math.min(model.blocks(), joined);
        LdscHeritability.Result fit;
        double inputMean = 0;
        LdscLiability transform;
        LdscLiability.Estimate scaled;
        try {
            if (kept < 3 || blocks > first)
                throw new IllegalArgumentException("Insufficient retained SNPs for the requested blocks. Check overlap, filters and --n-blocks");
            transform = scale(prevalence);
            if (sizes != null) {
                inputMean = java.util.Arrays.stream(n).map(x -> x / n.length).sum();
                if (!(inputMean > 0) || !Double.isFinite(inputMean))
                    throw new IllegalArgumentException("Mean input N exceeds numeric range. Check the retained sample sizes");
                boolean varying = false;
                // The estimator uses N in the regression and its weights, including delete-block fits.
                double firstN = n[0];
                for (int i = 0; i < n.length; i++) {
                    varying |= n[i] != firstN;
                    n[i] *= nFactor;
                    if (!(n[i] > 0) || !Double.isFinite(n[i]))
                        throw new IllegalArgumentException("Effective N exceeds numeric range at retained row "
                                + (i + 1) + ". Check N and n_factor");
                }
                if (varying && nFactor != 1)
                    warnings.add(id + ". Retained N varies. Verify a common n_factor is appropriate across SNPs.");
            }
            fit = LdscHeritability.fit(y, ld, w, n, reference.m(), blocks, model.intercept(), model.step());
            scaled = transform.heritability(fit.h2(), fit.h2StandardError());
        } catch (IllegalArgumentException | ArithmeticException | IOException ex) {
            failed++;
            warnings.add("FAIL2. " + id + ". " + ex.getMessage());
            traits.printRecord(id, "FAIL2", kept, data.outside(), size - joined, joined - kept, first, blocks, ex.getMessage());
            return;
        }
        if (kept < 200000)
            warnings.add(id + ". Fewer than 200000 regression SNPs. Review coverage and LD-score precision.");
        if (fit.h2() < 0 || fit.h2() > 1 || scaled.value() > 1)
            warnings.add(id + ". Unconstrained heritability outside [0,1]. Inspect uncertainty and reference compatibility.");
        if (fit.h2StandardError() == 0 || scaled.standardError() == 0)
            warnings.add(id + ". Zero heritability SE. Do not infer significance. Review the block estimates.");
        if (fit.ratio() == null && model.intercept() == null)
            warnings.add(id + ". Mean chi-square is at most 1. The attenuation ratio is undefined.");
        String mode = prevalence == null || prevalence.get(0).equals("NA") ? "observed" : "liability";
        estimates.printRecord(id, fit.h2(), fit.h2StandardError(), fit.intercept(), value(fit.interceptStandardError()),
                fit.meanChiSquare(), fit.lambdaGc(), value(fit.ratio()), value(fit.ratioStandardError()),
                scaled.value(), scaled.standardError(), mode, transform.factor(), fit.meanSampleSize(),
                reference.m(), fit.coefficient(), fit.coefficientStandardError());
        if (sizes != null) sizes.printRecord(id, kept, nFactor, inputMean, fit.meanSampleSize());
        int[] bounds = fit.fullSeparators();
        double[][] values = fit.deleteValues();
        for (int i = 0; i < blocks; i++)
            deletes.printRecord(id, i + 1, bounds[i], bounds[i + 1], values[i][0], values[i][1]);
        traits.printRecord(id, "OK", kept, data.outside(), size - joined, joined - kept, fit.step1Rows(), blocks, "");
        ok++;
    }
}
