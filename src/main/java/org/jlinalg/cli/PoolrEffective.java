/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import org.netlib.lapack.Dsyevr;
import org.netlib.util.intW;

/** Numerical kernels for poolr::meff. Inputs are validated by PoolrInputs. */
final class PoolrEffective {
    private PoolrEffective() {}

    record Estimate(String method, double raw, double count, Double parameter) {}

    // R's eigen(R)$values uses the symmetric solver with eigenvectors requested.
    static double[] spectrum(double[][] matrix) throws IOException {
        int n=matrix.length;
        if ((long)n*n>Integer.MAX_VALUE) throw new IOException("Matrix too large for dense LAPACK");
        double[] a=new double[n*n], vectors=new double[n*n], values=new double[n];
        for (int j=0;j<n;j++) {
            for (int i=j;i<n;i++) a[j*n+i]=matrix[i][j];
        }
        int[] support=new int[2*n];
        intW count=new intW(0), status=new intW(0);
        double[] query=new double[1];
        int[] iq=new int[1];
        Dsyevr.dsyevr("V","A","L",n,a,0,n,0,0,0,0,0,count,values,0,vectors,0,n,support,0,
                query,0,-1,iq,0,-1,status);
        if (status.val!=0 || !(query[0]>0 && query[0]<=Integer.MAX_VALUE && iq[0]>0))
            throw new IOException("Invalid LAPACK workspace query, status "+status.val);
        double[] work=new double[(int)query[0]];
        int[] iw=new int[iq[0]];
        Dsyevr.dsyevr("V","A","L",n,a,0,n,0,0,0,0,0,count,values,0,vectors,0,n,support,0,
                work,0,work.length,iw,0,iw.length,status);
        if (status.val!=0 || count.val!=n || !Arrays.stream(values).allMatch(Double::isFinite))
            throw new IOException("Incomplete correlation spectrum, LAPACK status "+status.val);
        for (int i=0;i<n/2;i++) {
            double last=values[n-1-i];
            values[n-1-i]=values[i];
            values[i]=last;
        }
        return values;
    }

    static Estimate estimate(String method, double[] eigen, double[][] r, Double parameter,
                             List<String> warnings) throws IOException {
        double m;
        if ("chen".equals(method)) {
            if (r==null) throw new IOException("Chen needs the original correlation matrix");
            double power=parameter==null ? 7 : parameter;
            if (!(power>=1 && Double.isFinite(power))) throw new IOException("Use a Chen power of at least one");
            parameter=power;
            double[] contributions=new double[r.length];
            for (int i=0;i<r.length;i++) {
                double sum=Arrays.stream(r[i]).map(x->Math.pow(Math.abs(x),power)).sum();
                contributions[i]=1/sum;
            }
            m=Arrays.stream(contributions).sum();
        } else {
            if (eigen==null || eigen.length<2) throw new IOException("Provide two or more eigenvalues");
            int k=eigen.length;
            switch (method) {
                case "nyholt" -> {
                    double mean=Arrays.stream(eigen).average().orElseThrow();
                    double ss=Arrays.stream(eigen).map(v->(v-mean)*(v-mean)).sum();
                    m=1+(k-1)*(1-(ss/(k-1))/k);
                }
                case "liji" -> {
                    double eps=Math.sqrt(Math.ulp(1.0));
                    m=Arrays.stream(eigen).map(v->{
                        double a=Math.abs(v)+eps;
                        return (a>=1 ? 1 : 0)+(a-Math.floor(a));
                    }).sum();
                }
                case "gao" -> {
                    double c=parameter==null ? .995 : parameter;
                    if (!(c>=0 && c<1)) throw new IOException("Use a Gao fraction in [0,1)");
                    parameter=c;
                    double[] sorted=eigen.clone();
                    Arrays.sort(sorted);
                    double sum=Arrays.stream(sorted).sum();
                    if (!(sum>0 && Double.isFinite(sum))) throw new IOException("Gao requires a positive spectral sum");
                    double running=0, correction=0;
                    int used=0;
                    for (int i=k-1;i>=0;i--) {
                        double delta=sorted[i]-correction;
                        double next=running+delta;
                        correction=(next-running)-delta;
                        running=next;
                        if (Math.abs(running/sum-c)<1e-13)
                            warnings.add("Gao is on a cutoff boundary. Compare the eigenvalues and strict > rule before use.");
                        if (running/sum>c) {
                            used=k-i;
                            break;
                        }
                    }
                    if (used==0) throw new IOException("No cumulative fraction exceeded the Gao cutoff");
                    m=used;
                }
                case "galwey" -> {
                    double[] pos=Arrays.stream(eigen).map(v->Math.max(v,0)).toArray();
                    if (Arrays.stream(eigen).anyMatch(v->v<0))
                        warnings.add("Galwey alone replaces negative eigenvalues by zero. Check the input correlations.");
                    double total=Arrays.stream(pos).sum();
                    if (!(total>0 && Double.isFinite(total))) throw new IOException("Galwey needs positive eigenvalues");
                    double roots=Arrays.stream(pos).map(Math::sqrt).sum();
                    m=roots*roots/total;
                }
                default -> throw new IOException("Unknown effective test estimator "+method);
            }
        }
        if (!Double.isFinite(m)) throw new IOException("Undefined effective count for "+method);
        if (!method.equals("gao") && m!=Math.rint(m) && Math.abs(m-Math.rint(m))<1e-10)
            warnings.add(method+" lies near an integer. Check the unrounded estimate before relying on the floored count.");
        return new Estimate(method,m,Math.floor(m),parameter);
    }
}
