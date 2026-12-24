/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.ArrayList;
import java.util.List;
import jdistlib.Normal;

/**
 * Saturated two-predictor genetic regression and ordered Cholesky decomposition.
 * S and its sampling covariance V use the same scale. V indexes the upper
 * triangle by row including the diagonal, equivalently vech(S) by column.
 */
public final class GeneticConditional {
    private GeneticConditional() {}

    /** Trait indices are zero-based. -1 means no target. NaN means unavailable. */
    public record Estimate(String statistic, int trait, int other, int target, double estimate,
                           double se, double z, double p, double lower, double upper) {}

    private static final double MIN_VARIANCE_FRACTION = 1e-12;
    private static final double MISSING = Double.NaN;
    private static final double CRITICAL = 1.959963984540054;
    private static final int MOMENTS = 6;

    /**
     * Either predictor can be the component to retain. Both orders are returned.
     * Every remaining trait is in turn the outcome. A null V requests estimates only.
     */
    public static List<Estimate> fit(double[][] s, double[][] v, int first, int second) {
        if (s == null || s.length < 2 || s.length > 24)
            throw new IllegalArgumentException("Supply 2 to 24 traits");
        int n = s.length;
        if (first == second || first < 0 || second < 0 || first >= n || second >= n)
            throw new IllegalArgumentException("Choose two different predictors present in S");
        validate(s, n, "S");
        for (int i = 0; i < n; i++)
            if (s[i][i] <= 0) throw new IllegalArgumentException("S requires positive genetic variances");
        if (v != null) validate(v, n * (n + 1) / 2, "V");
        var result = new ArrayList<Estimate>();
        new Block(s,v,first,second,-1,result).pair();
        for (int i = 0; i < n; i++)
            if (i != first && i != second) new Block(s,v,first,second,i,result).regression();
        return List.copyOf(result);
    }

    private static void validate(double[][] x, int n, String label) {
        if (x.length != n) throw new IllegalArgumentException("Check dimensions of " + label);
        double[] flat = new double[n*n];
        for (int i = 0; i < n; i++) {
            if (x[i] == null || x[i].length != n)
                throw new IllegalArgumentException("Expected square matrix " + label);
            System.arraycopy(x[i],0,flat,i*n,n);
        }
        try {
            GeneticCovarianceValidation.requirePositiveSemidefinite(flat,n);
        } catch (IllegalArgumentException e) {
            throw new IllegalArgumentException("Invalid " + label + ". " + e.getMessage(),e);
        }
    }

    private static int index(int n, int i, int j) {
        int lo = Math.min(i,j);
        return lo*n - lo*(lo-1)/2 + Math.abs(i-j);
    }

    // One derivative per distinct covariance. Off-diagonal entries are paired.
    private record Scalar(double x, double[] g) {
        Scalar {
            if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite estimate. Check scaling");
            for (double a : g) if (!Double.isFinite(a))
                throw new IllegalArgumentException("Nonfinite derivative. Check scaling and collinearity");
        }
        static Scalar seed(double value, int pos) {
            double[] gradient = new double[MOMENTS];
            gradient[pos] = 1;
            return new Scalar(value,gradient);
        }
        static Scalar constant(double value) { return new Scalar(value,new double[MOMENTS]); }
        Scalar combine(Scalar b, double value, double left, double right) {
            double[] d = new double[MOMENTS];
            for (int i = 0; i < MOMENTS; i++) d[i] = left*g[i] + right*b.g[i];
            return new Scalar(value,d);
        }
        Scalar minus(Scalar b) { return combine(b,x-b.x,1,-1); }
        Scalar times(Scalar b) { return combine(b,x*b.x,b.x,x); }
        Scalar over(Scalar b) { return combine(b,x/b.x,1/b.x,-(x/b.x)/b.x); }
        Scalar root() {
            double y = Math.sqrt(x);
            return combine(this,y,0.5/y,0);
        }
        Scalar complementSquare() { return constant(1).minus(times(this)); }
    }

    /** Only the six moments of this triplet have nonzero derivatives. */
    private static final class Block {
        private final int a, b, t;
        private final List<Estimate> output;
        private final double[][] sampling;
        private final Scalar aa, ab, bb, at, bt, tt, sa, sb, r, remaining;

        Block(double[][] s, double[][] v, int a, int b, int t, List<Estimate> output) {
            this.a = a;
            this.b = b;
            this.t = t;
            this.output = output;
            int n = s.length;
            int[] rows = {a,a,b,a,b,t}, cols = {a,b,b,t,t,t};
            int count = t < 0 ? 3 : MOMENTS;
            Scalar[] inputs = new Scalar[MOMENTS];
            int[] idx = new int[count];
            for (int i = 0; i < count; i++) {
                int row = rows[i], col = cols[i];
                idx[i] = index(n,row,col);
                inputs[i] = Scalar.seed(s[Math.min(row,col)][Math.max(row,col)],i);
            }
            sampling = v == null ? null : new double[count][count];
            if (v != null)
                for (int i = 0; i < count; i++) for (int j = 0; j < count; j++)
                    sampling[i][j] = v[Math.min(idx[i],idx[j])][Math.max(idx[i],idx[j])];
            aa = inputs[0]; ab = inputs[1]; bb = inputs[2];
            at = inputs[3]; bt = inputs[4]; tt = inputs[5];
            sa = aa.root(); sb = bb.root();
            r = ab.over(sa).over(sb);
            remaining = r.complementSquare();
            if (!(remaining.x > MIN_VARIANCE_FRACTION))
                throw new IllegalArgumentException("Predictors are collinear or lack independent variation");
        }

        void pair() {
            add("predictor_rg",a,b,r);
            add("variance_difference",a,b,aa.minus(bb));
            loadings(a,b,aa,sa,sb);
            loadings(b,a,bb,sb,sa);
        }

        // For trait i conditioned on j, the first latent factor has the sign of j.
        void loadings(int i, int j, Scalar variance, Scalar sd, Scalar adjustingSd) {
            add("adjustment_loading",i,j,adjustingSd);
            add("shared_loading",i,j,ab.over(adjustingSd));
            add("residual_loading",i,j,sd.times(remaining.root()));
            add("standardized_residual_loading",i,j,remaining.root());
            add("residual_variance",i,j,variance.times(remaining));
            add("residual_fraction",i,j,remaining);
        }

        void regression() {
            Scalar st = tt.root();
            Scalar x = at.over(sa).over(st), y = bt.over(sb).over(st);
            Scalar first = effects(a,b,x,y,at,bt,bb,sa,st);
            Scalar second = effects(b,a,y,x,bt,at,aa,sb,st);
            add("rg_difference",a,b,x.minus(y));
            add("beta_difference",a,b,first.minus(second));
            Scalar fraction = Scalar.constant(1).minus(first.times(x)).minus(second.times(y));
            if (fraction.x < -1e-12 || fraction.x > 1 + 1e-12)
                throw new IllegalArgumentException("Invalid outcome residual variance. Check S and predictor collinearity");
            add("outcome_residual_variance",a,b,tt.times(fraction));
        }

        Scalar effects(int i, int j, Scalar x, Scalar y, Scalar it, Scalar jt,
                       Scalar jj, Scalar si, Scalar st) {
            Scalar residual = x.minus(r.times(y));
            Scalar beta = residual.over(remaining);
            Scalar slope = beta.times(st).over(si);
            Scalar unique = residual.over(remaining.root());
            Scalar other = y.complementSquare();
            Scalar sharedCov = ab.over(jj).times(jt);
            Scalar uniqueCov = it.minus(sharedCov);
            add("rg",i,j,x);
            add("slope",i,j,slope);
            add("beta",i,j,beta);
            // Holding observed scales fixed gives the standardized-refit SE.
            add("beta_fixed_scale",i,j,slope.times(Scalar.constant(si.x/st.x)));
            add("residual_rg",i,j,unique);
            Scalar partial = other.x > MIN_VARIANCE_FRACTION ? unique.over(other.root()) : null;
            if (Math.abs(unique.x) > 1 + 1e-12 || (partial != null && Math.abs(partial.x) > 1 + 1e-12))
                throw new IllegalArgumentException("Invalid conditional correlation. Check S and predictor collinearity");
            add("partial_rg",i,j,partial);
            add("shared_covariance",i,j,sharedCov);
            add("residual_covariance",i,j,uniqueCov);
            add("shared_fraction",i,j,it.x == 0 ? null : sharedCov.over(it));
            add("unique_fraction",i,j,it.x == 0 ? null : uniqueCov.over(it));
            return beta;
        }

        private double standardError(Scalar q) {
            double sum = 0, magnitude = 0;
            for (int i = 0; i < sampling.length; i++) for (int j = 0; j < sampling.length; j++) {
                double term = q.g[i]*sampling[i][j]*q.g[j];
                sum += term;
                magnitude += Math.abs(term);
            }
            if (!Double.isFinite(magnitude) || !Double.isFinite(sum) || sum < -1e-12*magnitude)
                throw new IllegalArgumentException("Invalid propagated variance. Check V, scale and trait order");
            // A singular V can cancel every term of a contrast. A few residual
            // rounding units must not become an arbitrarily large Wald statistic.
            return sum <= 64 * Math.ulp(magnitude) ? 0 : Math.sqrt(sum);
        }

        private void add(String name, int i, int j, Scalar q) {
            double value = q == null ? MISSING : q.x;
            double se = sampling == null || q == null ? MISSING : standardError(q);
            double z = MISSING, p = MISSING, lower = MISSING, upper = MISSING;
            if (se > 0) {
                z = value/se;
                p = 2*Normal.cumulative(-Math.abs(z),0,1,true,false);
                lower = value - CRITICAL*se;
                upper = value + CRITICAL*se;
                if (!Double.isFinite(z) || !Double.isFinite(p) || !Double.isFinite(lower) || !Double.isFinite(upper))
                    throw new IllegalArgumentException("Nonfinite Wald result. Check data scale");
            }
            output.add(new Estimate(name,i,j,t,value,se,z,p,lower,upper));
        }
    }
}
