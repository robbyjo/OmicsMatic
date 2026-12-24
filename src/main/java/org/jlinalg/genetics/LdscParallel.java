/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import org.jlinalg.mrpresso.MrPressoRandom;
import org.netlib.lapack.Dsyevr;
import org.netlib.util.intW;

/** Parallel analysis of multivariate LDSC estimates. S and V must use the same scale. */
public final class LdscParallel {
    private LdscParallel() {}

    /** A negative count means no such rank, reported as Inf or NA. */
    public record Retention(double[] thresholds, int beforeFirstBelow, int lastAbove) {}
    public record Adequacy(double overall, double[] perTrait) {}

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static void square(double[][] matrix, int n, String name) {
        require(matrix != null && matrix.length == n, "Check dimensions of " + name);
        for (int i = 0; i < n; i++) {
            require(matrix[i] != null && matrix[i].length == n, "Expected square " + name);
            for (int j = 0; j <= i; j++) {
                double x = matrix[i][j], y = matrix[j][i];
                require(Double.isFinite(x) && Double.isFinite(y), "Nonfinite entry in " + name);
                require(Math.abs(x-y) <= 1e-13 * Math.max(1, Math.max(Math.abs(x),Math.abs(y))),
                        "Expected symmetric " + name + " at rows " + (i+1) + " and " + (j+1));
            }
        }
    }

    /** DSYEVR uses the lower triangle. Reverse its ascending order as in R's symmetric eigen(). */
    private record Spectrum(double[] value, double[] basis) {
        double vector(int row, int rank) { return basis[(value.length-1-rank)*value.length+row]; }
    }

    private static Spectrum eigen(double[][] m) {
        int n = m.length;
        double[] a = new double[n*n], v = new double[n*n], w = new double[n];
        for (int j=0;j<n;j++) for (int i=j;i<n;i++) a[j*n+i]=m[i][j];
        intW count=new intW(0), status=new intW(0);
        double[] work=new double[64*n];
        int[] iw=new int[10*n];
        Dsyevr.dsyevr("V","A","L",n,a,0,n,0,0,0,0,0,count,w,0,v,0,n,new int[2*n],0,
                work,0,work.length,iw,0,iw.length,status);
        require(status.val==0 && count.val==n, "Symmetric eigensolver failed. Check the input scale");
        double[] descending=new double[n];
        for (int i=0;i<n;i++) {
            descending[i]=w[n-1-i];
            require(Double.isFinite(descending[i]), "Nonfinite eigenvalue. Check input scale");
        }
        return new Spectrum(descending,v);
    }

    private static Spectrum observed(double[][] s, boolean standardized) {
        require(s != null && s.length>=2 && s.length<=24,"Supply 2 to 24 traits");
        square(s,s.length,"S");
        if (standardized) for (int i=0;i<s.length;i++)
            require(Math.abs(s[i][i]-1)<=1e-12,"P150 requires S_Stand with unit diagonal and matched V_Stand");
        return eigen(s);
    }

    /** Preserve negative observed eigenvalues, including those of noisy genetic correlations. */
    public static double[] values(double[][] s, boolean standardized) {
        return observed(s,standardized).value;
    }

    /** Measures of sampling adequacy. Leave singular and zero-denominator cases undefined. */
    public static Adequacy kmo(double[][] s) {
        Spectrum e=observed(s,false);
        int n=s.length;
        double[] msa=new double[n];
        Arrays.fill(msa,Double.NaN);
        if (e.value[n-1]<=1e-12*e.value[0]) return new Adequacy(Double.NaN,msa);
        double[][] inv=new double[n][n];
        for (int i=0;i<n;i++) for (int j=0;j<n;j++) for (int k=0;k<n;k++)
            inv[i][j]+=e.vector(i,k)*e.vector(j,k)/e.value[k];
        double sum=0, total=0;
        for (int i=0;i<n;i++) {
            double a=0,b=0;
            for (int j=0;j<n;j++) if (i!=j) {
                double cor=s[i][j]/Math.sqrt(s[i][i])/Math.sqrt(s[j][j]);
                double partial=inv[i][j]/Math.sqrt(inv[i][i])/Math.sqrt(inv[j][j]);
                a+=cor*cor;
                b+=partial*partial;
            }
            if (a+b>0) msa[i]=a/(a+b);
            sum+=a;
            total+=a+b;
        }
        return new Adequacy(total>0 ? sum/total : Double.NaN,msa);
    }

    /** Convert one simulated packed lower triangle (column order) to PCA eigenvalues. */
    public static double[] packedValues(double[] packed, int traits) {
        require(traits>=2 && traits<=24 && packed.length==traits*(traits+1)/2,"Wrong simulated matrix size");
        double[][] m=new double[traits][traits];
        int at=0;
        for (int j=0;j<traits;j++) for (int i=j;i<traits;i++) {
            double x=packed[at++];
            require(Double.isFinite(x),"Nonfinite simulated covariance");
            m[i][j]=m[j][i]=x;
        }
        return eigen(m).value;
    }

    /** Match MASS::mvrnorm's relative PSD test. Negative roots inside tolerance are zero. */
    private static Spectrum checkV(double[][] v,int traits,boolean diagonal) {
        int pairs=traits*(traits+1)/2;
        square(v,pairs,"V");
        if (diagonal) {
            double[][] only=new double[pairs][pairs];
            for (int i=0;i<pairs;i++) only[i][i]=v[i][i];
            v=only;
        }
        Spectrum e=eigen(v);
        require(e.value[pairs-1]>=-1e-6*Math.abs(e.value[0]),
                "V fails the MASS positive semidefinite check. Verify the sampling matrix and trait order");
        return e;
    }

    public static double minimum(double[][] v, int traits, boolean diagonal) {
        require(traits>=2 && traits<=24,"Supply 2 to 24 traits");
        Spectrum e=checkV(v,traits,diagonal);
        return e.value[e.value.length-1];
    }

    /** Simulate the full matrix first, then optionally the diagonal-only baseline on the same stream. */
    public static Map<String,double[][]> simulate(double[][] s, double[][] v, boolean standardized,
                                                int seed, int replicates, boolean diagonal) {
        observed(s,standardized);
        require(replicates>=1 && replicates<=100000,"Use 1 to 100000 replications");
        int k=s.length, pairs=k*(k+1)/2;
        var rng=new MrPressoRandom(seed,MrPressoRandom.Sampling.REJECTION);
        var result=new LinkedHashMap<String,double[][]>();
        double[] mean=new double[pairs];
        for (int j=0,at=0;j<k;at+=k-j,j++) mean[at]=standardized ? 1 : s[j][j];
        for (int pass=0;pass<(diagonal ? 2 : 1);pass++) {
            Spectrum e=checkV(v,k,pass!=0);
            double[] scale=new double[pairs], z=new double[pairs], packed=new double[pairs];
            for (int i=0;i<pairs;i++) scale[i]=Math.sqrt(Math.max(e.value[i],0));
            double[][] draws=new double[replicates][];
            for (int r=0;r<replicates;r++) {
                for (int j=0;j<pairs;j++) z[j]=rng.standardNormal()*scale[j];
                for (int i=0;i<pairs;i++) {
                    double value=0;
                    for (int j=0;j<pairs;j++) value+=e.vector(i,j)*z[j];
                    packed[i]=mean[i]+value;
                }
                draws[r]=packedValues(packed,k);
            }
            result.put(pass==0 ? "FULL" : "DIAGONAL",draws);
        }
        return result;
    }

    /** R type-7 quantiles by rank. Never sort ranks across replicates. */
    public static Retention compare(double[] observed, double[][] draws, double percentile) {
        require(percentile>=0 && percentile<=1 && draws.length>0 && observed.length>0,"Check percentile and draws");
        int first=-1,last=-1,n=draws.length;
        double[] col=new double[n], q=new double[observed.length];
        double pos=1+(n-1)*percentile;
        int lo=(int)Math.floor(pos)-1,hi=(int)Math.ceil(pos)-1;
        double f=pos-Math.floor(pos);
        for (int k=0;k<q.length;k++) {
            require(Double.isFinite(observed[k]),"Nonfinite observed value");
            for (int i=0;i<n;i++) {
                require(draws[i].length==q.length && Double.isFinite(draws[i][k]),"Check simulated eigenvalue ranks");
                col[i]=draws[i][k];
            }
            Arrays.sort(col);
            q[k]=col[lo]==col[hi] ? col[lo] : (1-f)*col[lo]+f*col[hi];
            if (observed[k]<q[k] && first<0) first=k;
            if (observed[k]>q[k]) last=k+1;
        }
        return new Retention(q,first,last);
    }
}
