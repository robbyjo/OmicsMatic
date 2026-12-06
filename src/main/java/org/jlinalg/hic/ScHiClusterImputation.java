/*
 * Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later
 *
 * Numerical procedure adapted from scHiCluster v1.3.2, impute/impute_chromosome.py.
 * Copyright (c) 2019-2021 Jingtian Zhou
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */
package org.jlinalg.hic;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Chromosome-level cis contact imputation from scHiCluster 1.3.2. COO indices are chromosome-local. */
public final class ScHiClusterImputation {
    private ScHiClusterImputation() { }

    public record Options(int resolution, boolean logscale, double pad, double std, double rp, double tol,
                          long windowSize, long stepSize, long outputDist, double minCutoff) {
        public Options {
            if (resolution < 1 || windowSize < 0 || stepSize < 0 || outputDist < 0)
                throw new IllegalArgumentException("Invalid resolution, window, step or output distance");
            if (!Double.isFinite(pad) || pad < 0 || !Double.isFinite(std) || std < 0
                    || !Double.isFinite(rp) || rp < 0 || rp > 1 || !Double.isFinite(tol) || tol < 0
                    || !Double.isFinite(minCutoff))
                throw new IllegalArgumentException("Invalid smoothing, restart, tolerance or output threshold");
        }
    }

    /** Iterations and final Frobenius change in one local random walk. rp=1 bypasses iteration. */
    public record Window(int start, int size, int iterations, double delta, boolean converged) { }

    /** Sorted upper-triangle COO. The arrays belong to this result and never alias the input. */
    public record Result(int[] row, int[] col, float[] values, List<Window> windows) {
        public Result { windows = List.copyOf(windows); }
    }

    /** Accept Cooler pixels from symmetric-upper or square storage; both are expanded as in Cooler.fetch. */
    public static Result impute(int bins, int[] row, int[] col, double[] counts, boolean symmetricUpper, Options o) {
        if (bins < 1 || row.length != col.length || row.length != counts.length)
            throw new IllegalArgumentException("Expected a nonempty chromosome and equally sized COO arrays");
        Row[] contacts = rows(bins);
        for (int i = 0; i < row.length; i++) {
            int a = row[i], b = col[i];
            double x = counts[i];
            if (a < 0 || b < 0 || a >= bins || b >= bins || (symmetricUpper && a > b)
                    || !Double.isFinite(x) || x < 0)
                throw new IllegalArgumentException("Invalid Cooler cis pixel at index " + i);
            if (a == b || x == 0) continue;
            if (o.logscale) x = Math.log1p(x) / Math.log(2);
            if (symmetricUpper) x *= 2;  // Cooler already mirrored its upper-triangle storage before A+A.T.
            contacts[a].append(b,x);
            contacts[b].append(a,x);
        }
        Scratch scratch = new Scratch(bins);
        for (int i = 0; i < bins; i++) {
            Row r = contacts[i];
            for (int k = 0; k < r.size; k++) scratch.add(r.col[k], r.val[k]);
            contacts[i] = scratch.take(false);
        }
        if (o.pad > 0) {
            // scipy.ndimage converts the input to float32 and writes float32 after each axis.
            for (Row r : contacts) for (int k=0; k<r.size; k++) r.val[k] = (float)r.val[k];
            if (o.std > 1e-15) {
                double[] weights = gaussian(o.std,o.pad);
                if (weights.length > 1) {
                    contacts = gaussianAxis(contacts,weights,scratch);
                    contacts = transpose(gaussianAxis(transpose(contacts),weights,scratch));
                }
            }
        }

        long ws = o.windowSize / o.resolution, ss = o.stepSize / o.resolution, distance = o.outputDist / o.resolution;
        var diagnostics = new ArrayList<Window>();
        Row[] e;
        if (ws >= bins || o.rp == 1) {
            var walk = walk(transition(contacts,0,bins),o.rp,o.tol,scratch);
            diagnostics.add(walk.diagnostic(0,bins));
            e = walk.matrix;
        } else {
            if (ws < 1 || ss < 1) throw new IllegalArgumentException("Local RWR requires window and step of at least one bin");
            // Larger steps all keep the complete first window and an empty terminal mask.
            ss = Math.min(ss, 5L * bins + 1);
            int size = (int)ws, last = bins-size;
            e = rows(bins);
            // The source appends the terminal window even when its start is off the step grid.
            for (long start = 0; ; start = ss >= last-start ? last : start+ss) {
                int begin=(int)start;
                var walk=walk(transition(contacts,begin,size),o.rp,o.tol,scratch);
                diagnostics.add(walk.diagnostic(begin,size));
                long lower = begin == last ? (last/ss*2+1)*ss + 3*ws - 2L*bins : ws-ss;
                for (int i=0; i<size; i++) {
                    Row patch=walk.matrix[i], previous=e[begin+i];
                    for (int k=0; k<previous.size; k++) scratch.add(previous.col[k],previous.val[k]);
                    for (int k=0; k<patch.size; k++) {
                        int j=patch.col[k];
                        long sum=(long)i+j;
                        boolean mask = (begin==0 || sum>=lower) && (begin==last || sum<ws+ss);
                        if (mask && Math.abs(i-j)<=distance) scratch.add(begin+j,patch.val[k]);
                    }
                    // The float64 mask promotes the addition; assignment into source E stores float32.
                    e[begin+i] = scratch.take(true);
                }
                if (begin==last) break;
            }
        }
        return normalize(e,distance,o.minCutoff,diagnostics,scratch);
    }

    private static double[] gaussian(double sigma, double truncate) {
        double extent = Math.floor(truncate*sigma + 0.5);
        if (extent > (Integer.MAX_VALUE-1)/2)
            throw new IllegalArgumentException("Gaussian kernel exceeds array capacity");
        int radius=(int)extent;
        double[] w=new double[2*radius+1];
        double sum=0;
        for (int i=0; i<w.length; i++) {
            double z=(i-radius)/sigma;
            w[i]=Math.exp(-0.5*z*z);
            sum+=w[i];
        }
        for (int i=0; i<w.length; i++) w[i]/=sum;
        return w;
    }

    // scipy 'mirror' reflects across the center of the boundary sample (whole-sample symmetry).
    private static int mirror(long index, int n) {
        if (n==1) return 0;
        long period=2L*n-2;
        long j=Math.floorMod(index,period);
        return (int)(j<n ? j : period-j);
    }

    private static Row[] gaussianAxis(Row[] a, double[] weights, Scratch scratch) {
        Row[] result = new Row[a.length];
        int radius=weights.length/2;
        for (int i=0; i<a.length; i++) {
            for (int k=0; k<weights.length; k++) {
                Row r=a[mirror((long)i+k-radius,a.length)];
                for (int at=0; at<r.size; at++) scratch.add(r.col[at],weights[k]*r.val[at]);
            }
            result[i]=scratch.take(true);
        }
        return result;
    }

    /** Extract and row-scale by reciprocal column sums, preserving isolated-bin self loops. */
    private static Row[] transition(Row[] contacts, int begin, int n) {
        double[] sums=new double[n];
        Row[] p=rows(n);
        for (int i=0; i<n; i++) {
            Row r=contacts[i+begin];
            int first=Arrays.binarySearch(r.col,0,r.size,begin);
            for (int k=first<0 ? -first-1 : first; k<r.size; k++) {
                int j=r.col[k]-begin;
                if (j>=n) break;
                if (j==i) continue;
                p[i].append(j,r.val[k]);
                sums[j]+=r.val[k];
            }
        }
        for (int i=0; i<n; i++) {
            if (sums[i]==0) {
                p[i].append(i,1);
                sums[i]=1;
            }
            double scale=1/sums[i];
            for (int j=0; j<p[i].size; j++) p[i].val[j]=(float)(scale*p[i].val[j]);
        }
        return p;
    }

    private record Walk(Row[] matrix, int iterations, double delta, boolean converged) {
        Window diagnostic(int start,int size) { return new Window(start,size,iterations,delta,converged); }
    }

    private static Walk walk(Row[] p, double rp, double tol, Scratch scratch) {
        if (rp==1) return new Walk(p,0,0,true);
        Row[] q=p;
        double delta=0;
        float keep=(float)(1-rp),restart=(float)rp;
        for (int iter=1; iter<=30; iter++) {
            // Right-hand factor in P * (Q * (1 - rp) + rp * I), with the source float32 operations.
            Row[] rhs = new Row[p.length];
            for (int i=0; i<p.length; i++) {
                Row r=q[i];
                for (int k=0; k<r.size; k++) scratch.add(r.col[k],(float)r.val[k]*keep);
                scratch.add(i,restart);
                rhs[i]=scratch.take(true);
            }
            Row[] next=new Row[p.length];
            double squares=0;
            for (int i=0; i<p.length; i++) {
                Row r=p[i];
                for (int k=0; k<r.size; k++) {
                    Row right=rhs[r.col[k]];
                    float left=(float)r.val[k];
                    for (int m=0; m<right.size; m++)
                        scratch.addFloat(right.col[m],left*(float)right.val[m]);
                }
                next[i]=scratch.take(true);
                squares+=differenceSquared(q[i],next[i]);
            }
            delta=(float)Math.sqrt(squares);
            if (delta<tol) return new Walk(next,iter,delta,true);
            q=next;
        }
        return new Walk(q,30,delta,false);
    }

    private static double differenceSquared(Row a, Row b) {
        int i=0,j=0;
        double sum=0;
        while (i<a.size || j<b.size) {
            float d;
            if (j==b.size || (i<a.size && a.col[i]<b.col[j])) d=(float)a.val[i++];
            else if (i==a.size || b.col[j]<a.col[i]) d=(float)b.val[j++];
            else d=(float)a.val[i++]-(float)b.val[j++];
            sum+=d*d;
        }
        return sum;
    }

    private static Result normalize(Row[] e, long distance, double cutoff, List<Window> windows, Scratch scratch) {
        Row[] t=transpose(e);
        float[] sum=new float[e.length];
        for (int i=0; i<e.length; i++) {
            Row a=e[i],b=t[i];
            for (int k=0; k<a.size; k++) scratch.add(a.col[k],a.val[k]);
            for (int k=0; k<b.size; k++) scratch.add(b.col[k],b.val[k]);
            e[i]=scratch.take(true);
            for (int k=0; k<e[i].size; k++) sum[e[i].col[k]]+=(float)e[i].val[k];
        }
        for (int i=0; i<sum.length; i++)
            sum[i]=sum[i]==0 ? 1f : 1f/(float)Math.sqrt(sum[i]);
        int total=0;
        for (int i=0; i<e.length; i++) {
            Row r=e[i];
            int used=0;
            for (int k=0; k<r.size; k++) {
                int j=r.col[k];
                if (j<i || (long)j-i>distance) continue;
                float v=(sum[i]*(float)r.val[k])*sum[j];
                if (!Float.isFinite(v)) throw new ArithmeticException("Nonfinite normalized contact");
                if (v!=0 && (cutoff<=0 || v>(float)cutoff)) {
                    r.col[used]=j; r.val[used++]=v;
                }
            }
            r.size=used;
            total=Math.addExact(total,used);
        }
        int[] rows=new int[total],cols=new int[total];
        float[] values=new float[total];
        int at=0;
        for (int i=0; i<e.length; i++) for (int k=0; k<e[i].size; k++) {
            rows[at]=i; cols[at]=e[i].col[k]; values[at++]=(float)e[i].val[k];
        }
        return new Result(rows,cols,values,windows);
    }

    private static Row[] rows(int n) {
        Row[] result=new Row[n];
        for (int i=0; i<n; i++) result[i]=new Row(0);
        return result;
    }

    private static Row[] transpose(Row[] a) {
        int[] sizes=new int[a.length];
        for (Row row:a) for (int k=0; k<row.size; k++) sizes[row.col[k]]++;
        Row[] t=new Row[a.length];
        for (int i=0; i<a.length; i++) t[i]=new Row(sizes[i]);
        for (int i=0; i<a.length; i++) for (int k=0; k<a[i].size; k++)
            t[a[i].col[k]].append(i,a[i].val[k]);
        return t;
    }

    /** Primitive sparse rows avoid hashes, boxed cells and quadratic masks. */
    private static final class Row {
        int[] col;
        double[] val;
        int size;
        Row(int capacity) { col=new int[capacity]; val=new double[capacity]; }
        void append(int j,double v) {
            if (size==col.length) {
                int capacity=Math.max(4,Math.addExact(size,size/2+1));
                col=Arrays.copyOf(col,capacity); val=Arrays.copyOf(val,capacity);
            }
            col[size]=j; val[size++]=v;
        }
    }

    /** One row accumulator, reset in proportion to its nonzero candidates. */
    private static final class Scratch {
        final double[] sum;
        final int[] touched;
        final boolean[] present;
        int size;
        Scratch(int n) { sum=new double[n]; touched=new int[n]; present=new boolean[n]; }
        void add(int col,double value) {
            if (!present[col]) { present[col]=true; touched[size++]=col; }
            sum[col]+=value;
        }
        void addFloat(int col,float value) {
            if (!present[col]) { present[col]=true; touched[size++]=col; }
            sum[col]=(float)sum[col]+value;
        }
        Row take(boolean cast) {
            Arrays.sort(touched,0,size);
            Row row=new Row(size);
            for (int i=0; i<size; i++) {
                int col=touched[i];
                double value=cast ? (float)sum[col] : sum[col];
                if (value!=0) row.append(col,value);
                sum[col]=0; present[col]=false;
            }
            size=0;
            return row;
        }
    }
}
