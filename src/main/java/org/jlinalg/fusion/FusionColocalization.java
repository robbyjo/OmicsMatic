/* SPDX-License-Identifier: GPL-3.0-only
 * FUSION.assoc_test.R at 9346c1222bffbb34499fa7a8e23c1b701b55cb05.
 * See META-INF/licenses/FUSION-NOTICE.txt and FUSION-GPL-3.0.txt.
 */
package org.jlinalg.fusion;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import org.jlinalg.coloc.ColocAbf;
import org.jlinalg.coloc.ColocAbfInput;
import org.jlinalg.coloc.ColocAbfResult;

/** FUSION's classical COLOC branch on matched, reference-oriented summary data. */
public final class FusionColocalization {
    private FusionColocalization() {}

    public record Variant(String id, long position, double z, double weight, double top1,
                          double beta, double se) {}

    /** A null coloc result means that no posterior is available. Always inspect status. */
    public record Result(String status, FusionAssociation.Result association,
                         ColocAbfResult coloc, List<String> warnings) {
        public Result { warnings = List.copyOf(warnings); }
    }

    /** The effect-size path is selected by the presence of both input columns, once per dataset. */
    public static Result analyze(List<Variant> panel, double[] ld, String model, double eqtlN,
                                 boolean hasEffects, int gwasN, double threshold,
                                 double maxImpute, double minR2) {
        if (model == null || model.isBlank() || !(threshold >= 0 && threshold <= 1))
            throw new IllegalArgumentException("Supply a selected model and a COLOC P threshold in [0,1]");
        if (!hasEffects && gwasN < 1)
            throw new IllegalArgumentException("Supply --gwas-n or both BETA and SE columns");
        int n = panel.size();
        if (n < 1 || n > FusionAssociation.MAX_VARIANTS)
            throw new IllegalArgumentException("Supply 1 to " + FusionAssociation.MAX_VARIANTS + " matched SNPs");
        var ids = new ArrayList<String>(n);
        var seen = new HashSet<String>();
        long[] positions = new long[n];
        double[] z = new double[n], weights = new double[n], qtl = new double[n];
        int zeroed = 0;
        for (int i = 0; i < n; i++) {
            Variant v = panel.get(i);
            if (v.id == null || v.id.isBlank() || !seen.add(v.id) || v.position < 1)
                throw new IllegalArgumentException("Use unique SNP identifiers and positive base positions");
            ids.add(v.id);
            positions[i] = v.position;
            z[i] = v.z;
            weights[i] = v.weight;
            if (Double.isInfinite(v.top1)) throw new IllegalArgumentException("Infinite top1 weight");
            if (Double.isNaN(v.top1)) zeroed++;
            qtl[i] = Double.isNaN(v.top1) ? 0 : v.top1;
            if (model.equals("top1") && qtl[i] != (Double.isNaN(v.weight) ? 0 : v.weight))
                throw new IllegalArgumentException("A selected top1 model must use the same WEIGHT and top1 column");
        }
        var fit = FusionAssociation.testPrepared(z, weights, ld,
                new FusionAssociation.Options(maxImpute, minR2, model.startsWith("top1")));
        var warnings = new ArrayList<>(fit.warnings());
        if (zeroed > 0) warnings.add("FUSION replaced " + zeroed + " missing top1 weights with zero.");
        if (!fit.complete()) return new Result(fit.status().name(), fit, null, warnings);
        if (!(fit.pValue() < threshold)) return new Result("ABOVE_THRESHOLD", fit, null, warnings);
        if (!Double.isFinite(eqtlN) || eqtlN < 1) {
            warnings.add("COLOC skipped. Supply an eQTL sample size via N, panel N or model N.tot.");
            return new Result("MISSING_EQTL_N", fit, null, warnings);
        }
        // In the original matrix top1 is modified in place only when it is the selected column.
        if (model.equals("top1")) qtl = fit.effectiveWeights();
        double[] completed = fit.completedZ();
        double[] qBeta = new double[n], qVar = new double[n], gBeta = new double[n], gVar = new double[n];
        for (int i = 0; i < n; i++) {
            qBeta[i] = qtl[i] / Math.sqrt(eqtlN);
            qVar[i] = 1 / eqtlN;
            if (hasEffects) {
                Variant v = panel.get(i);
                if (!Double.isFinite(v.beta) || !Double.isFinite(v.se)) {
                    warnings.add("COLOC skipped. Restore missing GWAS BETA or SE. A supplied GWAS N cannot fill missing effects.");
                    return new Result("MISSING_GWAS_EFFECT", fit, null, warnings);
                }
                if (!(v.se > 0)) throw new IllegalArgumentException("GWAS SE must be positive");
                gBeta[i] = v.beta;
                gVar[i] = v.se * v.se;
            } else {
                gBeta[i] = completed[i] / Math.sqrt(gwasN);
                gVar[i] = 1.0 / gwasN;
            }
        }
        // FUSION hard-codes quantitative traits with sdY=1 for both sides, including binary GWAS.
        var type = ColocAbfInput.TraitType.QUANTITATIVE;
        var first = new ColocAbfInput(type, ids, qBeta, qVar, null, null, eqtlN, 1.0, null, positions);
        var second = new ColocAbfInput(type, ids, gBeta, gVar, null, null,
                hasEffects ? null : (double)gwasN, 1.0, null, positions);
        var result = ColocAbf.analyze(first, second);
        warnings.addAll(result.warnings());
        return new Result("OK", fit, result, warnings);
    }
}
