/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import java.util.function.DoubleUnaryOperator;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.BrentOptimizer;
import org.apache.commons.math3.optim.univariate.SearchInterval;
import org.apache.commons.math3.optim.univariate.UnivariateObjectiveFunction;

/** Null-model LD consistency and conditional z diagnostics from susieR's susie_utils.R. */
final class SusieRssMath {
    private SusieRssMath() {}

    record Fit(double s, double used, int rank, double smallest, double[] z, double[] mean,
               double[] variance, double[] residual, double[] logLR, double[] grid, AshrSqp.Fit mixture) {}

    static Fit fit(SusieRssInput input, double n, double tolerance, String method, double fixed,
                   int iterations, boolean estimateOnly, List<String> warnings) {
        double[] z = input.z().clone();
        if (Double.isFinite(n)) {
            for (int i=0;i<z.length;i++) {
                double denom = z[i]*z[i]+n-2;
                if (!Double.isFinite(denom) || denom<=0)
                    throw new IllegalArgumentException("Cannot adjust z for sample size at "+input.ids().get(i));
                z[i] = finite(z[i]*Math.sqrt((n-1)/denom));
            }
        } else {
            warnings.add("No sample size supplied. The calculation assumes a large sample and small effects.");
        }

        // Columns of V are eigenvectors. Each objective evaluation uses only the diagonal
        // of the precision matrix and its product with z, never a new matrix inverse.
        var eigen = new EigenDecomposition(new Array2DRowRealMatrix(input.ld(),false));
        double[][] v = eigen.getV().getData();
        double[] d = eigen.getRealEigenvalues();
        int rank = 0;
        double smallest = Double.POSITIVE_INFINITY;
        double[] projection = new double[z.length];
        for (int j=0;j<d.length;j++) {
            smallest = Math.min(smallest,finite(d[j]));
            if (d[j]<tolerance) d[j]=0;
            else rank++;
            for (int i=0;i<z.length;i++) projection[j]+=v[i][j]*z[i];
            finite(projection[j]);
        }
        if (smallest < -tolerance)
            warnings.add("LD is not positive semidefinite. Minimum eigenvalue "+smallest+
                    ". Negative eigenvalues were set to zero. Check ancestry, missingness and panel construction.");
        if (rank<z.length) warnings.add((z.length-rank)+" eigenvalues below "+tolerance+
                " treated as zero. Review LD rank, tolerance and redundant markers.");
        if (rank==0) throw new IllegalArgumentException("All LD eigenvalues fell below --r-tol");

        double s = switch (method) {
            case "null-mle" -> optimize(x -> likelihood(x,d,projection));
            case "null-pseudomle" -> optimize(x -> conditional(x,v,d,projection,z,null,null));
            case "null-partialmle" -> partial(rank,d,projection);
            case "fixed" -> fixed;
            default -> throw new IllegalArgumentException("Unknown diagnostic method "+method);
        };
        if (finite(s)<0) throw new IllegalArgumentException("Require nonnegative s");
        if (estimateOnly) return new Fit(s,Double.NaN,rank,smallest,z,null,null,null,null,null,null);
        double used = s;
        if (s>1) {
            used = 0.8;
            warnings.add("s exceeds 1. Following kriging_rss, the conditional calculation uses 0.8. "+
                    "The original value is retained in diagnostic.tsv.");
        }
        double[] mean = new double[z.length], variance = new double[z.length], residual = new double[z.length];
        conditional(used,v,d,projection,z,mean,variance);
        double max = 1;
        for (int i=0;i<z.length;i++) {
            residual[i] = finite((z[i]-mean[i])/Math.sqrt(variance[i]));
            max = Math.max(max,Math.abs(residual[i]));
        }
        double upper = finite(2*max);
        int points = (int)Math.ceil(Math.log(upper/0.8)/Math.log(1.05));
        if (points>1024 || (long)points*z.length>2_000_000)
            throw new IllegalArgumentException("Extreme conditional differences. Check the complete likelihood grid and LD inputs");
        double[] grid = new double[points+1];
        for (int j=0;j<=points;j++) grid[j] = upper*Math.pow(1.05,j-points);

        double[][] scaled = new double[z.length][grid.length];
        for (int i=0;i<z.length;i++) {
            double best = componentLogs(residual[i],grid,scaled[i]);
            for (int j=0;j<grid.length;j++) scaled[i][j]=Math.exp(scaled[i][j]-best);
        }
        var fit = AshrSqp.unpenalized(scaled,iterations);
        double[] lr = new double[z.length];
        for (int i=0;i<z.length;i++) {
            double alternative = (z[i]+mean[i])/Math.sqrt(variance[i]);
            lr[i] = finite(logDensity(alternative,grid,fit.weights())-logDensity(residual[i],grid,fit.weights()));
        }
        return new Fit(s,used,rank,smallest,z,mean,variance,residual,lr,grid,fit);
    }

    private static double likelihood(double s,double[] d,double[] projection) {
        double logdet=0, quadratic=0;
        for (int j=0;j<d.length;j++) {
            double a=(1-s)*d[j]+s;
            logdet+=Math.log(a);
            quadratic+=(projection[j]/a)*projection[j];
        }
        return finite(0.5*logdet+0.5*quadratic);
    }

    private static double partial(int rank,double[] d,double[] projection) {
        if (rank==d.length) return 0;
        double sum=0;
        for (int j=0;j<d.length;j++) if (d[j]==0) sum+=projection[j]*projection[j];
        return sum/(d.length-rank);
    }

    private static double conditional(double s,double[][] v,double[] d,double[] projection,
                                      double[] z,double[] mean,double[] variance) {
        double[] inv = new double[d.length];
        for (int j=0;j<d.length;j++) {
            double a = (1-s)*d[j]+s;
            inv[j] = a==0 ? 0 : finite(1/a);
        }
        double sum=0;
        for (int i=0;i<z.length;i++) {
            double diag=0, other=0;
            for (int j=0;j<d.length;j++) {
                double q=v[i][j]*inv[j];
                diag+=q*v[i][j];
                other+=q*(projection[j]-v[i][j]*z[i]);
            }
            if (!(finite(diag)>0)) throw new IllegalArgumentException("Nonpositive conditional precision at row "+(i+1));
            double var=finite(1/diag), mu=finite(-var*other);
            if (mean!=null) {
                mean[i]=mu;
                variance[i]=var;
            } else {
                double u=(z[i]-mu)/Math.sqrt(var);
                sum+=0.5*(Math.log(2*Math.PI)+Math.log(var)+u*u);
            }
        }
        return finite(sum);
    }

    private static double optimize(DoubleUnaryOperator objective) {
        // The default R optim(method="Brent") tolerance is sqrt(machine epsilon).
        double eps = Math.sqrt(Math.ulp(1.0));
        var brent = new BrentOptimizer(eps,eps/3);
        return brent.optimize(new MaxEval(256),new UnivariateObjectiveFunction(objective::applyAsDouble),
                GoalType.MINIMIZE,new SearchInterval(0,1,(3-Math.sqrt(5))/2)).getPoint();
    }

    // Terms constant within a row cancel in mixture fitting and in the likelihood ratio.
    private static double componentLogs(double u,double[] grid,double[] row) {
        double best = Double.NEGATIVE_INFINITY;
        for (int k=0;k<grid.length;k++) {
            double a=u/grid[k];
            row[k] = -Math.log(grid[k])-0.5*a*a;
            best = Math.max(best,row[k]);
        }
        return finite(best);
    }

    private static double logDensity(double z,double[] grid,double[] weights) {
        double[] log = new double[grid.length];
        double best = componentLogs(z,grid,log), sum=0;
        for (int k=0;k<grid.length;k++) sum+=Math.exp(log[k]-best)*(weights[k]+1e-15);
        return finite(best+Math.log(sum));
    }

    private static double finite(double x) {
        if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite RSS calculation. Inspect scale and LD precision");
        return x;
    }
}
