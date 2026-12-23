/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import org.netlib.lapack.Dgesvd;
import org.netlib.lapack.Dsyev;
import org.netlib.util.intW;

/** Two-group normalized spectral clustering and concordance for SNFtool's C=2 analysis. */
public final class SnfConcordance {
    private SnfConcordance() {}

    public record Partition(int[] labels, double gap, boolean ambiguous) {}

    public static Partition cluster(double[][] affinity) {
        int n=affinity.length;
        if (n<3) throw new IllegalArgumentException("Require at least three observations");
        var degree=new double[n];
        for (int i=0; i<n; i++) {
            if (affinity[i].length!=n) throw new IllegalArgumentException("Expected a square affinity matrix");
            for (int j=0; j<n; j++) {
                double w=affinity[i][j];
                if (!Double.isFinite(w) || w<0 || (j<i && affinity[j][i]!=w))
                    throw new IllegalArgumentException("Invalid affinity");
                degree[i]+=w;
            }
            if (!Double.isFinite(degree[i]) || degree[i]<=0)
                throw new IllegalArgumentException("Check row sums before clustering");
        }
        double[] laplacian=new double[Math.multiplyExact(n,n)], eigen=new double[n];
        for (int j=0; j<n; j++) for (int i=0; i<=j; i++)
            laplacian[i+n*j]=((i==j ? degree[i] : 0)-affinity[i][j])/Math.sqrt(degree[i])/Math.sqrt(degree[j]);
        var info=new intW(0);
        double[] work=new double[64*n];
        Dsyev.dsyev("V","U",n,laplacian,0,n,eigen,0,work,0,work.length,info);
        if (info.val!=0) throw new IllegalArgumentException("Spectral clustering failed to converge");
        // For a connected graph the two smallest absolute eigenvalues are its first two modes.
        Integer[] order=new Integer[n];
        for (int i=0; i<n; i++) order[i]=i;
        java.util.Arrays.sort(order,java.util.Comparator.comparingDouble(i -> Math.abs(eigen[i])));
        double gap=Math.abs(eigen[order[2]])-Math.abs(eigen[order[1]]);
        boolean ambiguous=gap<=1e-10;
        double[][] embedding=new double[n][2];
        for (int i=0; i<n; i++) {
            double x=laplacian[i+n*order[0]], y=laplacian[i+n*order[1]], r=Math.hypot(x,y);
            if (!(r>0)) return new Partition(new int[0],gap,true);
            embedding[i][0]=x/r;
            embedding[i][1]=y/r;
        }
        return new Partition(discretize(embedding),gap,ambiguous);
    }

    private static int[] discretize(double[][] x) {
        int n=x.length;
        int[] labels=new int[n];
        // R rounds half integers to even and uses one-based rows.
        double[] first=x[(int)Math.rint(n/2.0)-1];
        int second=0;
        double best=Double.POSITIVE_INFINITY;
        for (int i=0; i<n; i++) {
            double similarity=Math.abs(first[0]*x[i][0]+first[1]*x[i][1]);
            if (similarity<best) { best=similarity; second=i; }
        }
        double[] rotation={first[0],first[1],x[second][0],x[second][1]};
        double last=0;
        for (int pass=0; pass<20; pass++) {
            double[] cross=new double[4];
            for (int i=0; i<n; i++) {
                double left=x[i][0]*rotation[0]+x[i][1]*rotation[1];
                double right=x[i][0]*rotation[2]+x[i][1]*rotation[3];
                int group=right>left ? 1 : 0;
                labels[i]=group+1;
                cross[group]+=x[i][0];
                cross[group+2]+=x[i][1];
            }
            // Orthogonal Procrustes update V U' of the 2x2 cross-product, column-major.
            double[] s=new double[2], u=new double[4], vt=new double[4], work=new double[128];
            intW info=new intW(0);
            Dgesvd.dgesvd("A","A",2,2,cross,0,2,s,0,u,0,2,vt,0,2,work,0,work.length,info);
            if (info.val!=0) throw new IllegalArgumentException("Spectral rotation failed");
            double loss=2*(n-(s[0]+s[1]));
            if (Math.abs(loss-last)<Math.ulp(1.0)) break;
            last=loss;
            for (int i=0; i<2; i++) for (int j=0; j<2; j++)
                rotation[i+2*j]=vt[2*i]*u[j]+vt[2*i+1]*u[j+2];
        }
        return labels;
    }

    /** Normalization by the geometric mean of entropies. Constant labels yield zero in calNMI. */
    public static double nmi(int[] a, int[] b) {
        if (a.length==0 || a.length!=b.length) throw new IllegalArgumentException("Check partition lengths");
        int[][] cells=new int[2][2];
        int[] rows=new int[2], cols=new int[2];
        int n=a.length;
        for (int i=0; i<n; i++) {
            if (a[i]<1 || a[i]>2 || b[i]<1 || b[i]>2) throw new IllegalArgumentException("Expected labels 1 or 2");
            cells[a[i]-1][b[i]-1]++;
            rows[a[i]-1]++;
            cols[b[i]-1]++;
        }
        if (rows[0]==0 || rows[1]==0 || cols[0]==0 || cols[1]==0) return 0;
        double mutual=0, h1=0, h2=0;
        for (int i=0; i<2; i++) {
            double x=(double)rows[i]/n, y=(double)cols[i]/n;
            h1-=x*Math.log(x);
            h2-=y*Math.log(y);
            for (int j=0; j<2; j++) if (cells[i][j]>0) {
                double joint=(double)cells[i][j]/n;
                mutual+=joint*Math.log(joint/(x*((double)cols[j]/n)));
            }
        }
        return Math.min(1,Math.max(0,mutual/Math.sqrt(h1*h2)));
    }
}
