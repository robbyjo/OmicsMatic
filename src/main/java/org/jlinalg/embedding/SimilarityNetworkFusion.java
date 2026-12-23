/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.*;

/** Equal view weights and a fixed iteration count, following the maxconway SNFtool 2.2 fork. */
public final class SimilarityNetworkFusion {
    private SimilarityNetworkFusion() {}
    private static final double EPS = Math.ulp(1.0);

    public record View(double[][] distances, double[][] affinity, int[] columns) {}

    /** Prepare a single view, retaining the selected feature column indices (zero based). */
    public static View prepare(double[][] data, String metric, int k, double sigma) {
        int n = data.length;
        if (n < 3 || k < 2 || k >= n || !(sigma > 0) || !Double.isFinite(sigma))
            throw new IllegalArgumentException("Require 2 <= k < sample count and a finite positive sigma");
        boolean pre = "precomputed".equals(metric), jaccard = "jaccard".equals(metric);
        boolean filter = "variance40".equals(metric);
        if (!pre && !jaccard && !filter && !"sqeuclidean".equals(metric))
            throw new IllegalArgumentException("Use sqeuclidean, variance40, jaccard or precomputed");
        int m = data[0].length;
        if (m==0 || (pre && m!=n)) throw new IllegalArgumentException("Check matrix dimensions");
        for (int i=0; i<n; i++) {
            if (data[i].length!=m) throw new IllegalArgumentException("Ragged feature matrix");
            for (int j=0; j<m; j++) {
                double v = data[i][j];
                if (!Double.isFinite(v)) throw new IllegalArgumentException("Provide complete finite values");
                if (jaccard && v!=0 && v!=1) throw new IllegalArgumentException("Jaccard features must be binary");
                if (pre && (v<0 || (i==j && v!=0) || (j<i && data[j][i]!=v)))
                    throw new IllegalArgumentException("Provide symmetric nonnegative distances with zero diagonal");
            }
        }
        int[] cols = columns(data,filter);
        double[][] d = new double[n][n];
        for (int i=0; i<n; i++) for (int j=0; j<i; j++) {
            double value = 0;
            if (pre) value = data[i][j];
            else if (jaccard) {
                int union = 0, both = 0;
                for (int c : cols) {
                    if (data[i][c]!=0 || data[j][c]!=0) union++;
                    if (data[i][c]!=0 && data[j][c]!=0) both++;
                }
                if (union==0) throw new IllegalArgumentException("Undefined Jaccard distance for two empty sets");
                value = 1 - (double)both/union;
            } else {
                for (int c : cols) {
                    double delta = data[i][c] - data[j][c];
                    value += delta*delta;
                }
            }
            d[i][j] = d[j][i] = finite(value);
        }
        return new View(d,affinity(d,k,sigma),pre ? new int[0] : cols);
    }

    private static int[] columns(double[][] x, boolean filter) {
        int m = x[0].length;
        if (!filter) return java.util.stream.IntStream.range(0,m).toArray();
        double[] variance = new double[m];
        Integer[] indices = new Integer[m];
        for (int j=0; j<m; j++) {
            indices[j]=j;
            double mean=0, ss=0;
            for (int i=0; i<x.length; i++) {
                double d=x[i][j]-mean;
                mean += d/(i+1);
                ss += d*(x[i][j]-mean);
            }
            variance[j] = finite(ss/(x.length-1));
        }
        Arrays.sort(indices, Comparator.<Integer>comparingDouble(i->variance[i]).reversed());
        // Stable sort keeps original feature order for a tie at the cutoff.
        return Arrays.stream(indices).limit((2L*m+4)/5).mapToInt(Integer::intValue).sorted().toArray();
    }

    private static double[][] affinity(double[][] d, int k, double sigma) {
        int n=d.length;
        double[] local=new double[n];
        for (int i=0; i<n; i++) {
            double[] order = d[i].clone();
            Arrays.sort(order);
            double sum=0;
            for (int j=1; j<=k; j++) sum += order[j];
            local[i]=finite(sum/k)+EPS;
        }
        double[][] a = new double[n][n];
        for (int i=0; i<n; i++) for (int j=0; j<=i; j++) {
            double scale=finite(sigma*((local[i]+local[j])/3 + d[i][j]/3 + EPS));
            if (scale<=0) throw new IllegalArgumentException("Affinity bandwidth underflow. Check sigma");
            double z=d[i][j]/scale;
            a[i][j]=a[j][i]=finite(Math.exp(-0.5*z*z)/Math.sqrt(2*Math.PI)/scale);
        }
        return a;
    }

    private static double finite(double x) {
        if (!Double.isFinite(x)) throw new IllegalArgumentException("Numeric overflow. Check feature scales and parameters");
        return x;
    }

    private static void normalize(double[][] a) {
        for (double[] row : a) {
            double sum=0;
            for (double v : row) sum+=v;
            if (!(finite(sum)>0)) throw new IllegalArgumentException("Empty affinity row. Check distances");
            for (int i=0; i<row.length; i++) row[i]/=sum;
        }
    }

    private static void symmetrize(double[][] a) {
        for (int i=0; i<a.length; i++)
            for (int j=0; j<i; j++) a[i][j]=a[j][i]=(a[i][j]+a[j][i])/2;
    }

    private record Neighbors(int[][] index, double[][] weights) {
        static Neighbors of(double[][] a, int k) {
            int n=a.length;
            int[][] idx=new int[n][k];
            double[][] w=new double[n][k];
            Integer[] order=new Integer[n];
            for (int i=0; i<n; i++) {
                for (int j=0; j<n; j++) order[j]=j;
                double[] row=a[i];
                Arrays.sort(order,Comparator.comparingDouble(j->row[j]));
                // The fork drops the first n-k entries of the ascending stable sort.
                for (int j=0; j<k; j++) idx[i][j]=order[n-k+j];
                Arrays.sort(idx[i]);
                for (int j=0; j<k; j++) w[i][j]=row[idx[i][j]];
            }
            normalize(w);
            return new Neighbors(idx,w);
        }

        /** Sparse left and transposed right multiplication, then diagonal reinforcement. */
        double[][] propagate(double[][] x) {
            int n=x.length;
            double[][] y=new double[n][n], z=new double[n][n];
            for (int i=0; i<n; i++) for (int t=0; t<index[i].length; t++) {
                double[] row=x[index[i][t]];
                double w=weights[i][t];
                for (int j=0; j<n; j++) y[i][j]+=w*row[j];
            }
            for (int i=0; i<n; i++) {
                for (int j=0; j<n; j++) {
                    double sum=0;
                    for (int t=0; t<index[j].length; t++) sum+=y[i][index[j][t]]*weights[j][t];
                    z[i][j]=finite(sum);
                }
                z[i][i]+=1;
            }
            symmetrize(z);
            return z;
        }
    }

    /** Synchronous diffusion. Input affinity matrices are left untouched. */
    public static double[][] fuse(List<double[][]> views, int k, int iterations) {
        int m=views.size();
        if (m<2 || iterations<1) throw new IllegalArgumentException("Use two or more views and positive iterations");
        int n=views.get(0).length;
        if (k<2 || k>=n) throw new IllegalArgumentException("Require 2 <= k < sample count");
        double[][][] current=new double[m][][];
        var neighborhoods=new Neighbors[m];
        for (int v=0; v<m; v++) {
            double[][] input=views.get(v);
            if (input.length!=n) throw new IllegalArgumentException("Different numbers of observations");
            double[][] a=new double[n][];
            for (int i=0; i<n; i++) {
                if (input[i].length!=n) throw new IllegalArgumentException("Expected a square affinity matrix");
                a[i]=input[i].clone();
                for (int j=0; j<n; j++)
                    if (finite(a[i][j])<0 || (j<i && a[i][j]!=a[j][i]))
                        throw new IllegalArgumentException("Invalid affinity matrix");
            }
            normalize(a);
            symmetrize(a);
            neighborhoods[v]=Neighbors.of(a,k);
            current[v]=a;
        }
        for (int pass=0; pass<iterations; pass++) {
            if (Thread.currentThread().isInterrupted()) throw new java.util.concurrent.CancellationException();
            double[][][] next=new double[m][][];
            for (int v=0; v<m; v++) {
                // In this fork equal bias contributes 1/(m-1), followed by a second division.
                double[][] average=new double[n][n];
                for (int other=0; other<m; other++) if (other!=v)
                    for (int i=0; i<n; i++) for (int j=0; j<n; j++)
                        average[i][j]+=current[other][i][j]/(m-1);
                for (double[] row:average) for (int j=0; j<n; j++) row[j]/=m-1;
                next[v]=neighborhoods[v].propagate(average);
            }
            current=next;
        }
        double[][] fused=new double[n][n];
        for (var layer:current) for (int i=0; i<n; i++) for (int j=0; j<n; j++) fused[i][j]+=layer[i][j];
        for (double[] row:fused) for (int j=0; j<n; j++) row[j]/=m;
        normalize(fused);
        symmetrize(fused);
        for (int i=0; i<n; i++) fused[i][i]+=0.5;
        return fused;
    }
}
