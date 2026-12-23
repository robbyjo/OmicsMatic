/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.coloc;

import java.util.*;
import static org.jlinalg.coloc.ColocAbfInput.TraitType.*;

/** Chen et al. GWAS comparison. One pre-aligned probe, one trait, in source order. */
public final class BrainProbeColoc {
    private BrainProbeColoc() {}

    /** For a quantitative GWAS, pass the actual N used for this row (possibly varying). */
    public record Pair(double frequency, double beta, double se, double gwasBeta, double gwasSe,
                       double gwasN) {
        public Pair {
            if (!(frequency > 0 && frequency < 1 && se > 0 && gwasSe > 0 && gwasN > 0)
                    || !Double.isFinite(beta) || !Double.isFinite(gwasBeta)
                    || !Double.isFinite(se) || !Double.isFinite(gwasSe) || !Double.isFinite(gwasN))
                throw new IllegalArgumentException("Check frequency, both effects, positive SEs and GWAS N");
        }
    }

    public record Result(double h0, double h1, double h2, double h3, double h4,
                         double qtlSd, Double gwasSd, List<ColocAbfResult.Variant> variants,
                         List<String> warnings) {
        public Result {
            variants = List.copyOf(variants);
            warnings = List.copyOf(warnings);
        }

        /** The GWAS text and the supplement use different boundaries. */
        public boolean articlePass() { return h4 > 0.8; }
        public boolean tablePass() { return h4 >= 0.8; }
    }

    /**
     * Use scalar GWAS N for phenotype SD estimation. In the script's N2 mode only the
     * initial probe uses per-row N for standardization. Neither trait is standardized
     * in the case-control script. Both scripts use the QTL frequency in both datasets.
     */
    public static Result analyze(List<Pair> rows, int qtlN, double scalarN, boolean caseControl) {
        if (rows.isEmpty() || qtlN <= 0 || !(scalarN > 0) || !Double.isFinite(scalarN))
            throw new IllegalArgumentException("Require paired statistics and positive sample sizes");
        int n = rows.size();
        var ids = new ArrayList<String>(n);
        double[] x = new double[n], vx = new double[n], y = new double[n], vy = new double[n], maf = new double[n];
        for (int i=0; i<n; i++) {
            var pair = rows.get(i);
            // coloc 5.1.0 creates these independent of the SNP labels used for lead reporting.
            ids.add("SNP." + (i + 1));
            double f = pair.frequency();
            maf[i] = Math.min(f,1-f);
            effect(x,vx,i,pair.beta(),pair.se(),f,qtlN,caseControl);
            effect(y,vy,i,pair.gwasBeta(),pair.gwasSe(),f,pair.gwasN(),caseControl);
        }
        var a = new ColocAbfInput(QUANTITATIVE,ids,x,vx,null,maf,(double)qtlN,null,null,null);
        var b = new ColocAbfInput(caseControl ? CASE_CONTROL : QUANTITATIVE,ids,y,vy,null,maf,scalarN,null,null,null);
        var r = ColocAbf.analyze(a,b);
        var warnings = new ArrayList<String>();
        for (var s : r.warnings()) if (!s.startsWith("PRIOR_")) warnings.add(s);

        // 5.1.0 keeps the original priors for large probes. The newer kernel adjusts
        // marginal and shared priors independently. The likelihoods are unchanged.
        var p = r.effectivePriors();
        var h = r.hypothesisPosteriors();
        if (p[0]!=1e-4 || p[1]!=1e-4 || p[2]!=1e-5) {
            double u = 1e-4/p[0], v = 1e-4/p[1];
            h[1] *= u;
            h[2] *= v;
            h[3] *= u*v;
            h[4] *= 1e-5/p[2];
            double sum = Arrays.stream(h).sum();
            for (int i=0; i<h.length; i++) h[i] /= sum;
            warnings.add("Large region. The study comparison keeps the fixed coloc 5.1.0 priors.");
        }
        // Restore row order after the kernel's character-key merge.
        var ordered = new ColocAbfResult.Variant[n];
        for (var variant : r.variants()) ordered[Integer.parseInt(variant.id().substring(4))-1] = variant;
        return new Result(h[0],h[1],h[2],h[3],h[4],r.trait1StandardDeviation(),
                r.trait2StandardDeviation(),List.of(ordered),warnings);
    }

    private static void effect(double[] b,double[] v,int i,double beta,double se,
                               double f,double n,boolean raw) {
        if (!raw) {
            double z = beta/se;
            double d = Math.sqrt(2*f*(1-f)*(n + z*z));
            beta = z/d;
            se = 1/d;
        }
        b[i] = beta;
        v[i] = se*se;
    }
}
