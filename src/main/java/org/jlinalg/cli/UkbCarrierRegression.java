/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import jdistlib.Normal;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.apache.commons.math3.util.MathArrays;

/** Quantitative R047 carrier contrast on a complete-case phenotype sample. */
final class UkbCarrierRegression {
    private UkbCarrierRegression() {}

    record Sample(double value, double age, double sex, double pc1, double pc2, double pc3, double pc4,
                  String batch) {}
    record Fit(String status, double beta, double se, int rank) {}
    private static final int COVARIATES = 6;

    private static Fit unavailable(String reason, int rank) {
        return new Fit(reason, Double.NaN, Double.NaN, rank);
    }

    static Fit fit(List<Sample> rows, BitSet carriers, boolean transform) throws IOException {
        int n = rows.size();
        if (carriers.length() > n) throw new IOException("Carrier index outside the phenotype sample");
        return prepare(rows,transform).fit(carriers);
    }

    static Design prepare(List<Sample> rows, boolean transform) throws IOException {
        int n=rows.size();
        if (n == 0) return new Design(unavailable("NO_RESIDUAL_DF", 0));
        var levels = new HashMap<String,Integer>();
        int[] group = new int[n];
        double[] y = new double[n];
        double[][] columns = new double[COVARIATES][n];
        int i = 0;
        for (Sample s : rows) {
            if (s.batch == null || s.batch.isBlank() || (s.sex != 0 && s.sex != 1))
                throw new IOException("Supply a nonempty batch and sex coded 0 or 1");
            group[i] = levels.computeIfAbsent(s.batch, key -> levels.size());
            y[i] = s.value == 0 ? 0 : s.value;
            columns[0][i] = s.age;
            columns[1][i] = s.sex;
            columns[2][i] = s.pc1;
            columns[3][i] = s.pc2;
            columns[4][i] = s.pc3;
            columns[5][i] = s.pc4;
            i++;
        }
        if (transform) inverseNormal(y);

        return prepare(y, columns, group, levels.size());
    }

    // Caller passes complete, owned arrays. The factor includes the intercept.
    // This preparation centers and normalizes y and columns in place.
    static Design prepare(double[] y, double[][] columns, int[] group, int batches) {
        int n = y.length;
        if (batches == n) return new Design(unavailable("NO_RESIDUAL_DF", n));
        int[] counts = new int[batches];
        for (int g : group) counts[g]++;
        center(y, group, counts);
        double scale = MathArrays.safeNorm(y);
        if (!Double.isFinite(scale)) return new Design(unavailable("NUMERIC_FAILURE", batches));
        if (scale > 0) divide(y, scale);
        for (double[] col : columns) {
            center(col, group, counts);
            double norm = MathArrays.safeNorm(col);
            if (!Double.isFinite(norm)) return new Design(unavailable("NUMERIC_FAILURE", batches));
            if (norm > 0) divide(col, norm);
        }

        // With the design stored transposed, V is the thin sample-space basis.
        // Never allocate the n-by-n projection matrix or invert normal equations.
        if (columns.length == 0)
            return new Design(group,counts,columns,y,scale,dot(y,y),1e-12,0,null);
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(columns, false));
        double[] singular = svd.getSingularValues();
        double tolerance = Math.max(1e-12, Math.ulp(1.0) * Math.max(n, columns.length));
        int k = 0;
        while (k < singular.length && singular[k] > tolerance * singular[0]) {
            double[] axis = svd.getV().getColumn(k++);
            columns[k-1] = axis;
            subtract(y, axis, dot(y, axis));
        }
        return new Design(group,counts,Arrays.copyOf(columns,k),y,scale,dot(y,y),tolerance,columns.length,null);
    }

    /** Cache only for a fixed sample set. A changed missingness pattern needs its own projection. */
    record Design(int[] group, int[] counts, double[][] basis, double[] y, double scale, double normY2,
                  double tolerance, int covariateCount, Fit failure) {
        private Design(Fit failure) { this(null,null,null,null,0,0,0,0,failure); }

        Fit fit(BitSet carriers) throws IOException {
            if (failure!=null) return failure;
            int n=y.length;
            if (carriers.length()>n) throw new IOException("Carrier index outside the phenotype sample");
            int rank=counts.length+basis.length;
            int positives=carriers.cardinality();
            if (positives==0 || positives==n) return unavailable("ALIASED_CARRIER",rank);
            // Sums over carriers suffice because the outcome and basis are batch-centered.
            int[] byBatch=new int[counts.length];
            for (int i=carriers.nextSetBit(0);i>=0;i=carriers.nextSetBit(i+1)) byBatch[group[i]]++;
            double ss=0;
            for (int j=0;j<counts.length;j++) ss+=(double)byBatch[j]*(counts[j]-byBatch[j])/counts[j];
            if (ss==0) return unavailable("ALIASED_CARRIER",rank);
            double raw=ss;
            for (double[] axis:basis) {
                double loading=sum(carriers,axis);
                ss-=loading*loading;
            }
            double xy=sum(carriers,y);
            double rss=normY2-xy*xy/ss;
            // Near either degeneracy, form the actual residuals to avoid subtractive cancellation.
            double slope,norm,residual;
            if (ss<=1e-6*raw || !(rss>1e-6*normY2)) {
                double[] x=new double[n];
                for (int i=carriers.nextSetBit(0);i>=0;i=carriers.nextSetBit(i+1)) x[i]=1;
                center(x,group,counts);
                for (double[] axis:basis) subtract(x,axis,dot(x,axis));
                norm=MathArrays.safeNorm(x);
                if (!(norm>Math.sqrt(raw)*tolerance)) return unavailable("ALIASED_CARRIER",rank);
                divide(x,norm);
                slope=dot(x,y);
                var errors=y.clone();
                subtract(errors,x,slope);
                residual=MathArrays.safeNorm(errors);
            } else {
                norm=Math.sqrt(ss);
                slope=xy/norm;
                residual=Math.sqrt(rss);
            }
            rank++;
            if (n<=rank) return unavailable("NO_RESIDUAL_DF",rank);
            if (scale==0 || residual<=tolerance) return unavailable("NO_RESIDUAL_VARIANCE",rank);
            double beta=(slope/norm)*scale;
            double se=(residual/Math.sqrt(n-rank)/norm)*scale;
            if (!Double.isFinite(beta) || !Double.isFinite(se) || !(se>0))
                return unavailable("NUMERIC_FAILURE",rank);
            return new Fit(basis.length<covariateCount ? "OK_REDUNDANT" : "OK",beta,se,rank);
        }

        private static double sum(BitSet chosen,double[] v) {
            double total=0, correction=0;
            for (int i=chosen.nextSetBit(0);i>=0;i=chosen.nextSetBit(i+1)) {
                double delta=v[i]-correction, next=total+delta;
                correction=(next-total)-delta;
                total=next;
            }
            return total;
        }
    }

    // Use the average of one-based tied ranks, then apply the normal quantile once.
    private static void inverseNormal(double[] y) {
        double[] sorted = y.clone();
        Arrays.sort(sorted);
        double[] z = new double[y.length];
        for (int start = 0, end; start < y.length; start = end) {
            end = start + 1;
            while (end < y.length && sorted[end] == sorted[start]) end++;
            double probability = (start + (double) end) / (2.0 * y.length);
            Arrays.fill(z, start, end, Normal.quantile(probability, 0, 1, true, false));
        }
        for (int i = 0; i < y.length; i++) y[i] = z[Arrays.binarySearch(sorted, y[i])];
    }

    private static void center(double[] v, int[] group, int[] counts) {
        // Subtract a reference first, so constant columns vanish exactly.
        double[] reference = new double[counts.length], sum = new double[counts.length];
        for (int i = 0; i < v.length; i++) reference[group[i]] = v[i];
        double[] correction = new double[counts.length];
        for (int i = 0; i < v.length; i++) {
            int g = group[i];
            v[i] -= reference[g];
            double delta = v[i] - correction[g];
            double next = sum[g] + delta;
            correction[g] = (next - sum[g]) - delta;
            sum[g] = next;
        }
        for (int g = 0; g < counts.length; g++) sum[g] /= counts[g];
        for (int i = 0; i < v.length; i++) v[i] -= sum[group[i]];
    }

    private static void divide(double[] v, double divisor) {
        for (int i = 0; i < v.length; i++) v[i] /= divisor;
    }

    private static void subtract(double[] v, double[] axis, double factor) {
        for (int i = 0; i < v.length; i++) v[i] -= factor * axis[i];
    }

    private static double dot(double[] x, double[] y) {
        double total = 0, correction = 0;
        for (int i = 0; i < x.length; i++) {
            double delta = x[i] * y[i] - correction;
            double next = total + delta;
            correction = (next - total) - delta;
            total = next;
        }
        return total;
    }
}
