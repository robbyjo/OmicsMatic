/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** Light-label log2 normalization and MSstats 4.8.7 row-first median polish. */
final class MsstatsPolish {
    private MsstatsPolish() {}

    static double median(double[] values,int n) {
        if (n==0) return Double.NaN;
        Arrays.sort(values,0,n);
        return (values[(n-1)/2]+values[n/2])*.5;
    }

    static double quantile(double[] sorted,int n,double fraction) {
        double x=(n-1)*fraction;
        int i=(int)x;
        if (i>=n-1 || x==i) return sorted[i];
        return (1-(x-i))*sorted[i]+(x-i)*sorted[i+1];
    }

    // Interpolate each observed distribution onto the full rank grid, then
    // map observed midranks back to the averaged reference distribution.
    static void normalizeRanks(double[][] runs) throws IOException {
        int size=runs[0].length;
        double[] target=new double[size];
        double[] work=new double[size];
        for (double[] run:runs) {
            int n=sortObserved(run,work);
            if (n<2) throw new IOException("Quantile normalization needs two observed features per run");
            for (int j=0;j<size;j++)
                target[j]+=quantile(work,n,(double)j/(size-1))/runs.length;
        }
        int[] ranks=new int[size];
        for (double[] run:runs) {
            int n=sortObserved(run,work);
            for (int a=0,b;a<n;a=b) {
                b=a+1;
                while (b<n && work[b]==work[a]) b++;
                Arrays.fill(ranks,a,b,a+b-1);
            }
            for (int j=0;j<size;j++) if (!Double.isNaN(run[j])) {
                int pos=Arrays.binarySearch(work,0,n,run[j]==0 ? 1 : run[j]);
                run[j]=quantile(target,size,ranks[pos]*.5/(n-1));
            }
        }
    }

    private static int sortObserved(double[] row,double[] work) {
        int n=0;
        for (double v:row) if (!Double.isNaN(v)) work[n++]=v==0 ? 1 : v;
        Arrays.sort(work,0,n);
        return n;
    }

    /** Mutates the filled run by feature matrix. Stop on the L1 residual criterion. */
    static double[] summarize(double[][] x) {
        int nr=x.length, nf=x[0].length;
        double[] rows=new double[nr],cols=new double[nf],work=new double[Math.max(nr,nf)];
        if (nf==1) {
            for (int r=0;r<nr;r++) rows[r]=x[r][0];
            return rows;
        }
        double grand=0, previous=0;
        for (int iter=0;iter<10;iter++) {
            for (int r=0;r<nr;r++) {
                System.arraycopy(x[r],0,work,0,nf);
                double change=median(work,nf);
                rows[r]+=change;
                for (int f=0;f<nf;f++) x[r][f]-=change;
            }
            System.arraycopy(cols,0,work,0,nf);
            double shift=median(work,nf);
            grand+=shift;
            for (int f=0;f<nf;f++) {
                cols[f]-=shift;
                for (int r=0;r<nr;r++) work[r]=x[r][f];
                double change=median(work,nr);
                cols[f]+=change;
                for (int r=0;r<nr;r++) x[r][f]-=change;
            }
            System.arraycopy(rows,0,work,0,nr);
            shift=median(work,nr);
            grand+=shift;
            for (int r=0;r<nr;r++) rows[r]-=shift;
            double norm=0;
            for (int f=0;f<nf;f++) for (double[] row:x) norm+=Math.abs(row[f]);
            if (norm==0 || Math.abs(norm-previous)<.01*norm) break;
            previous=norm;
        }
        for (int r=0;r<nr;r++) rows[r]+=grand;
        return rows;
    }
}
