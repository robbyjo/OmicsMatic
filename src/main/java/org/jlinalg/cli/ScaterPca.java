/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.function.Function;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.jlinalg.stats.SklearnPca;

/** Centered full SVD for small inputs and residual-checked symmetric Ritz iteration for large assays. */
final class ScaterPca {
    record Fit(double[][] rotation, double[] variances, String solver, int products, double maxRelativeResidual) {}
    private static final int MAX_RESTARTS = 100;

    private ScaterPca() {}

    static Fit fit(ScaterAssay a, int k, String solver) throws IOException {
        return fit(a,k,solver,1e-8);
    }

    static Fit fit(ScaterAssay a, int k, String solver, double residualTolerance) throws IOException {
        int n=a.cells.size(), p=a.features.size();
        long elements=(long)n*p;
        boolean small=elements<=2_000_000 && Math.min(n,p)<=256;
        if (solver.equals("dense") || (solver.equals("auto") && small)) {
            if (!small) throw new IOException("Dense PCA exceeds its bounded workspace. Choose --solver auto or sparse");
            double[][] x=new double[n][p];
            for (int c=0;c<n;c++) {
                for (int j=0;j<p;j++) x[c][j]=-a.offset[j];
                for (int z=a.start[c];z<a.start[c+1];z++) x[c][a.index[z]]+=a.values[z];
            }
            var fit=SklearnPca.fit(x,k,null,SklearnPca.Orientation.FEATURE);
            return new Fit(fit.loadings(),fit.explainedVariance(),"dense full SVD",0,0);
        }
        if (a.totalVariance==0) {
            double[][] axes=new double[p][k];
            for (int j=0;j<k;j++) axes[j][j]=1;
            return new Fit(axes,new double[k],"constant assay",0,0);
        }
        Function<double[],double[]> multiply=a::covarianceTimes;
        String method="sparse centered covariance products";
        long pairs=0;
        if (solver.equals("auto") && p<=1600) {
            for (int c=0;c<n;c++) {
                long degree=a.start[c+1]-a.start[c];
                pairs+=degree*(degree+1)/2;
                if (pairs>300_000_000) break;
            }
            if (pairs<=300_000_000) {
                double[][] cov=covariance(a);
                multiply=v->{
                    double[] y=new double[p];
                    for (int j=0;j<p;j++) y[j]=dot(cov[j],v);
                    return y;
                };
                method="cached selected-feature covariance";
            }
        }
        // Keep more search directions around clustered trailing axes for tight fits.
        long width=residualTolerance<1e-8 ? 4L*k+64 : Math.max(48L,2L*k+32);
        int limit=(int)Math.min(p,width);
        double directionTolerance=Math.min(1e-12,residualTolerance*0.01);
        if (Math.max((long)limit*p*40,(long)p*k*8)>Runtime.getRuntime().maxMemory()*0.6)
            throw new IOException("PCA basis exceeds heap capacity. Reduce --components or increase Java -Xmx");
        var random=new Random(2718L);
        var basis=new ArrayList<double[]>();
        int initial=Math.min(limit,k+6);
        for (int j=0;j<initial;j++) addRandom(basis,p,random);
        int products=0;
        for (int restart=0;restart<=MAX_RESTARTS;restart++) {
            var applied=new ArrayList<double[]>();
            for (int j=0;j<basis.size();j++) {
                double[] v=multiply.apply(basis.get(j));
                products++; applied.add(v);
                if (basis.size()<limit && !append(basis,v.clone(),directionTolerance*norm(v))) addRandom(basis,p,random);
            }
            double[][] projected=new double[limit][limit];
            for (int j=0;j<limit;j++) {
                for (int l=0;l<=j;l++) projected[j][l]=projected[l][j]=dot(basis.get(l),applied.get(j));
            }
            var eig=new EigenDecomposition(new Array2DRowRealMatrix(projected,false));
            int retained=Math.min(limit,k+6);
            var next=new ArrayList<double[]>();
            double[][] rotation=new double[p][k];
            double[] lambda=new double[k];
            double maxResidual=0;
            double largest=Math.max(0,eig.getRealEigenvalue(0));
            if (!(largest>0) || !Double.isFinite(largest))
                throw new IOException("Nonpositive or nonfinite PCA eigensystem. Check the numerical scale of the assay");
            for (int pc=0;pc<retained;pc++) {
                double[] v=new double[p], av=pc<k ? new double[p] : null;
                double[] coeff=eig.getEigenvector(pc).toArray();
                for (int j=0;j<limit;j++) {
                    axpy(v,coeff[j],basis.get(j));
                    if (av!=null) axpy(av,coeff[j],applied.get(j));
                }
                next.add(v);
                if (pc>=k) continue;
                lambda[pc]=Math.max(0,eig.getRealEigenvalue(pc));
                axpy(av,-lambda[pc],v);
                maxResidual=Math.max(maxResidual,norm(av)/largest);
                int pivot=0;
                for (int j=1;j<p;j++) if (Math.abs(v[j])>Math.abs(v[pivot])) pivot=j;
                double sign=v[pivot]<0 ? -1 : 1;
                for (int j=0;j<p;j++) rotation[j][pc]=sign*v[j];
            }
            if (maxResidual<=residualTolerance) return new Fit(rotation,lambda,method,products,maxResidual);
            if (limit==p) break;
            basis.clear();
            for (double[] v:next) {
                if (!append(basis,v,1e-12)) throw new IOException("Loss of orthogonality in the PCA basis");
            }
        }
        throw new IOException("The PCA eigenvectors did not reach the "+residualTolerance+" covariance residual tolerance. "
                +"Check the input scale, reduce --components or use the corresponding original PCA workflow");
    }

    private static double[][] covariance(ScaterAssay a) {
        int p=a.features.size(), n=a.cells.size();
        double[][] cov=new double[p][p];
        for (int c=0;c<n;c++) {
            for (int z=a.start[c];z<a.start[c+1];z++) {
                int j=a.index[z];
                double x=a.values[z];
                for (int v=a.start[c];v<=z;v++) {
                    int i=a.index[v];
                    cov[Math.max(i,j)][Math.min(i,j)]+=x*a.values[v];
                }
            }
        }
        for (int i=0;i<p;i++) for (int j=0;j<=i;j++) {
            double value=(cov[i][j]-n*a.offset[i]*a.offset[j])/(n-1);
            cov[i][j]=cov[j][i]=value;
        }
        return cov;
    }

    private static void addRandom(List<double[]> basis,int p,Random random) throws IOException {
        for (int tries=0;tries<3;tries++) {
            double[] v=new double[p];
            for (int i=0;i<p;i++) v[i]=random.nextGaussian();
            if (append(basis,v,1e-12)) return;
        }
        throw new IOException("Could not build a full PCA search basis");
    }

    private static boolean append(List<double[]> basis,double[] v,double minNorm) {
        // Reorthogonalization is important for null spaces and close eigenvalues.
        for (int pass=0;pass<2;pass++) for (double[] q:basis) axpy(v,-dot(v,q),q);
        double length=norm(v);
        if (!(length>minNorm) || !Double.isFinite(length)) return false;
        for (int i=0;i<v.length;i++) v[i]/=length;
        basis.add(v);
        return true;
    }

    private static void axpy(double[] y,double a,double[] x) {
        for (int i=0;i<y.length;i++) y[i]+=a*x[i];
    }
    private static double dot(double[] x,double[] y) {
        double sum=0;
        for (int i=0;i<x.length;i++) sum+=x[i]*y[i];
        return sum;
    }
    private static double norm(double[] v) { return Math.sqrt(dot(v,v)); }
}
