/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** Residual-contrast MINQUE and Fisher-scoring REML, with deterministic traces. */
final class StudyHeritability {
    private StudyHeritability() {}
    private record State(RealMatrix precision, double objective) {}
    private record Fit(RealVector estimates, RealMatrix covariance, int iterations) {}

    static void run(String mode, Path path, Path dir, Map<String,String> opts,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        var data = StudyGrms.read(path,opts,manifest);
        if (mode.equals("mph-original")) {
            StudyMphOriginal.run(data,dir,opts,manifest,warnings);
            data.check();
            return;
        }
        boolean he = mode.equals("he");
        int n = data.y().length, p = data.design()[0].length, m = data.strata().size();
        if (!he && m<2) throw new IOException("GREML-LDMS needs at least two prespecified MAF/LD strata");
        if ((160.0+32.0*m)*n*n > Runtime.getRuntime().maxMemory()/2.0)
            throw new IOException("Dense residual contrasts exceed available heap. Increase -Xmx or use mph-original for REML");
        var x = new Array2DRowRealMatrix(data.design(),false);
        QRDecomposition qr = new QRDecomposition(x,1e-10);
        if (!qr.getSolver().isNonSingular()) throw new IOException("Remove redundant fixed effects");
        // Q has orthonormal columns spanning the complement of the fixed effects.
        RealMatrix q = qr.getQ().getSubMatrix(0,n-1,p,n-1);
        RealVector y = q.preMultiply(new ArrayRealVector(data.y(),false));
        double norm = y.getNorm();
        if (norm <= 1e-12 * new ArrayRealVector(data.y(),false).getNorm() || !Double.isFinite(norm))
            throw new IOException("No usable phenotype variation after adjustment");
        List<RealMatrix> kernels = new ArrayList<>();
        List<String> names = new ArrayList<>();
        for (var s : data.strata()) {
            RealMatrix k = s.matrix(n);
            double min = Arrays.stream(new EigenDecomposition(k).getRealEigenvalues()).min().orElseThrow();
            if (min < -1e-6*Math.max(1,k.getTrace()/n))
                throw new IOException("Indefinite GRM. Check matrix order and scaling for "+s.name());
            kernels.add(sym(q.transpose().multiply(k.multiply(q))));
            names.add(s.name());
        }
        data.check();
        kernels.add(MatrixUtils.createRealIdentityMatrix(n-p));
        names.add("err");
        Fit fit = estimate(kernels,y,he,warnings);
        manifest.put("iterations",fit.iterations);
        manifest.put("method",he ? "single MINQUE at residual identity" : "unconstrained REML, exact traces");
        manifest.put("se_method",he ? "Gaussian plug-in MINQUE" : "inverse expected information");
        write(dir,names,fit,warnings);
    }

    private static RealMatrix sym(RealMatrix a) {
        return a.add(a.transpose()).scalarMultiply(0.5);
    }

    private static RealMatrix combine(List<RealMatrix> kernels, RealVector v) {
        RealMatrix result = kernels.get(0).scalarMultiply(v.getEntry(0));
        for (int j=1; j<kernels.size(); j++)
            result = result.add(kernels.get(j).scalarMultiply(v.getEntry(j)));
        return result;
    }

    private static State evaluate(RealMatrix v, RealVector y) {
        try {
            var chol = new CholeskyDecomposition(v,1e-9,1e-12);
            var l = chol.getL();
            double objective = y.dotProduct(chol.getSolver().solve(y));
            for (int i=0; i<y.getDimension(); i++) objective += 2*Math.log(l.getEntry(i,i));
            if (Double.isFinite(objective)) return new State(sym(chol.getSolver().getInverse()),objective);
        } catch (NonPositiveDefiniteMatrixException e) {
            // Try a shorter step inside the positive definite covariance region.
        }
        return null;
    }

    // Entries are tr(P K_i P K_j), twice the expected information when P=V^-1.
    private static RealMatrix traces(List<RealMatrix> kernels, RealMatrix p) {
        List<RealMatrix> products = kernels.stream().map(p::multiply).toList();
        int k = kernels.size(), n = p.getRowDimension();
        double[][] t = new double[k][k];
        for (int i=0; i<k; i++) {
            RealMatrix a = products.get(i);
            for (int j=0; j<=i; j++) {
                RealMatrix b = products.get(j);
                double sum = 0;
                for (int u=0; u<n; u++)
                    for (int v=0; v<n; v++) sum += a.getEntry(u,v)*b.getEntry(v,u);
                t[i][j] = t[j][i] = sum;
            }
        }
        return new Array2DRowRealMatrix(t,false);
    }

    private static Fit estimate(List<RealMatrix> kernels, RealVector y, boolean he,
                                List<String> warnings) throws IOException {
        int k = kernels.size(), n = y.getDimension();
        RealVector v = new ArrayRealVector(k);
        v.setEntry(k-1,1);
        // Scaling y conditions the likelihood solve without changing fractions.
        double scale = y.getNorm()/Math.sqrt(n);
        y = y.mapDivide(scale);
        State state = new State(MatrixUtils.createRealIdentityMatrix(n),y.dotProduct(y));
        for (int iteration=1; iteration<=100; iteration++) {
            RealMatrix t = traces(kernels,state.precision);
            var spectrum = new SingularValueDecomposition(t);
            if (!(spectrum.getConditionNumber()<1e12))
                throw new IOException("Unidentifiable variance components. Remove redundant GRMs or fixed effects");
            RealMatrix inverse = sym(spectrum.getSolver().getInverse());
            RealVector z = state.precision.operate(y), rhs = new ArrayRealVector(k);
            for (int i=0; i<k; i++) rhs.setEntry(i,z.dotProduct(kernels.get(i).operate(z)));
            RealVector next = inverse.operate(rhs);
            if (he) {
                RealMatrix fitted = combine(kernels,next);
                RealMatrix covariance = null;
                if (evaluate(fitted,y)!=null) {
                    covariance = inverse.multiply(traces(kernels,fitted)).multiply(inverse)
                            .scalarMultiply(2*Math.pow(scale,4));
                } else {
                    warnings.add("The one-step covariance is not positive definite. Standard errors are unavailable.");
                }
                return new Fit(next.mapMultiply(scale*scale),covariance,1);
            }
            RealVector change = next.subtract(v);
            if (change.getNorm()<1e-8*(1+v.getNorm())) {
                return new Fit(v.mapMultiply(scale*scale),inverse.scalarMultiply(2*Math.pow(scale,4)),iteration);
            }
            boolean accepted = false;
            for (double step=1; step>=1e-10; step/=2) {
                RealVector trial = v.add(change.mapMultiply(step));
                State proposed = evaluate(combine(kernels,trial),y);
                if (proposed!=null && proposed.objective<=state.objective+1e-12*n) {
                    state = proposed;
                    v = trial;
                    accepted = true;
                    break;
                }
            }
            if (!accepted) break;
        }
        throw new IOException("REML did not converge. Check GRM overlap, sample size and model conditioning");
    }

    private static Object se(RealVector c, RealMatrix covariance) throws IOException {
        if (covariance==null) return "NA";
        double value = c.dotProduct(covariance.operate(c));
        if (!Double.isFinite(value) || value < -1e-12)
            throw new IOException("Unstable covariance. Check GRM scale and collinearity");
        return Math.sqrt(Math.max(0,value));
    }

    private static void write(Path dir, List<String> names, Fit fit, List<String> warnings)
            throws IOException {
        int k = names.size();
        RealVector ones = new ArrayRealVector(k,1);
        double total = ones.dotProduct(fit.estimates);
        if (!(total>0) || !Double.isFinite(total))
            throw new IOException("No positive finite total variance. Check the phenotype and normalized GRMs");
        if (fit.estimates.getMinValue()<0)
            warnings.add("Unconstrained variance estimates include negative values. Fractions can fall outside [0,1].");
        try (var out = VariantScoreAnalysis.output(dir,"results.tsv","component","variance","se_variance",
                "fraction","se_fraction","iterations")) {
            for (int i=0; i<=k; i++) {
                RealVector c = new ArrayRealVector(k);
                if (i<k) c.setEntry(i,1);
                else for (int j=0; j<k-1; j++) c.setEntry(j,1);
                double variance = c.dotProduct(fit.estimates), fraction = variance/total;
                RealVector gradient = c.subtract(ones.mapMultiply(fraction)).mapDivide(total);
                out.printRecord(i==k ? "total_genetic" : names.get(i),variance,se(c,fit.covariance),
                        fraction,se(gradient,fit.covariance),fit.iterations);
            }
        }
        if (fit.covariance!=null)
            try (var out = VariantScoreAnalysis.output(dir,"covariance.tsv","component_1","component_2","covariance")) {
                for (int i=0; i<k; i++)
                    for (int j=0; j<k; j++)
                        out.printRecord(names.get(i),names.get(j),fit.covariance.getEntry(i,j));
            }
    }
}
