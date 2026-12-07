/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import libsvm.svm;
import libsvm.svm_model;
import libsvm.svm_node;
import libsvm.svm_parameter;
import libsvm.svm_problem;

/** Relative digital cytometry using three linear nu-SVR fits and the lowest reconstructed-mixture RMSE. */
public final class RelativeFractionSvr {
    private final svm_node[][] genes;
    private final int types;

    public record Fit(double[] fractions, double nu, double correlation, double rmse) {
        public Fit { fractions = fractions.clone(); }
        @Override public double[] fractions() { return fractions.clone(); }
    }

    public RelativeFractionSvr(double[][] signature) {
        if (signature.length < 2 || signature[0].length < 2)
            throw new IllegalArgumentException("A signature needs two or more shared genes and cell types");
        types = signature[0].length;
        long count = (long)signature.length * types;
        for (double[] row : signature) {
            if (row.length != types) throw new IllegalArgumentException("Ragged signature matrix");
            for (double value : row)
                if (!Double.isFinite(value)) throw new IllegalArgumentException("Invalid signature expression");
        }
        // R traverses a matrix column first when it calculates mean(x) and sd(as.vector(x)).
        ExtendedSum total = new ExtendedSum();
        for (int k = 0; k < types; k++)
            for (double[] row : signature) total.add(row[k]);
        double mean = total.dividedBy(count);
        ExtendedSum squares = new ExtendedSum();
        for (int k = 0; k < types; k++)
            for (double[] row : signature) {
                double deviation = row[k] - mean;
                squares.add(deviation * deviation);
            }
        double sd = Math.sqrt(squares.value() / (count - 1));
        if (!(sd>0) || !Double.isFinite(sd)) throw new IllegalArgumentException("The shared signature needs finite nonzero variance");
        genes = new svm_node[signature.length][types];
        for (int i=0;i<genes.length;i++) {
            for (int k=0;k<types;k++) {
                svm_node node = new svm_node();
                node.index = k+1;
                node.value = (signature[i][k]-mean)/sd;
                genes[i][k] = node;
            }
        }
    }

    public Fit estimate(double[] mixture) {
        if (mixture.length!=genes.length) throw new IllegalArgumentException("Mixture and signature gene counts differ");
        ExtendedSum sum = new ExtendedSum();
        for (double value : mixture) sum.add(value);
        double mean = sum.dividedBy(mixture.length);
        ExtendedSum squares = new ExtendedSum();
        for (double value : mixture) {
            double deviation = value - mean;
            squares.add(deviation * deviation);
        }
        double sd = Math.sqrt(squares.value() / (mixture.length - 1));
        if (!(sd>0) || !Double.isFinite(sd)) throw new IllegalArgumentException("The shared mixture expression needs finite nonzero variance");
        var problem = new svm_problem();
        problem.l = genes.length;
        problem.x = genes;
        problem.y = Arrays.stream(mixture).map(x -> (x-mean)/sd).toArray();
        Fit best=null;
        for (double nu : new double[]{0.25,0.5,0.75}) {
            var params = new svm_parameter();
            params.svm_type = svm_parameter.NU_SVR;
            params.kernel_type = svm_parameter.LINEAR;
            params.nu = nu;
            params.C = 1.0;
            params.eps = 0.001;
            params.cache_size = 40;
            params.shrinking = 1;
            svm_model model = svm.svm_train(problem,params);
            double[] w = new double[types];
            for (int i=0;i<model.l;i++)
                for (svm_node s:model.SV[i]) w[s.index-1]+=model.sv_coef[0][i]*s.value;
            for (int k=0;k<types;k++) w[k]=Math.max(0,w[k]);
            double total=Arrays.stream(w).sum();
            if (!(total>0) || !Double.isFinite(total)) continue;
            for (int k=0;k<types;k++) w[k]/=total;
            double[] predicted = new double[genes.length];
            double error=0, avg=0;
            for (int i=0;i<genes.length;i++) {
                for (int k=0;k<types;k++) predicted[i] += genes[i][k].value*w[k];
                double diff=predicted[i]-problem.y[i];
                error+=diff*diff;
                avg+=predicted[i]/genes.length;
            }
            double rmse=Math.sqrt(error/genes.length);
            if (best!=null && rmse>=best.rmse()) continue;
            double square=0,cross=0;
            for (int i=0;i<genes.length;i++) {
                double centered=predicted[i]-avg;
                square+=centered*centered;
                cross+=centered*problem.y[i];
            }
            double corr=cross/Math.sqrt(square*(genes.length-1));
            best=new Fit(w,nu,corr,rmse);
        }
        if (best==null) throw new IllegalArgumentException("No nu-SVR fit had positive finite cell-type weight");
        return best;
    }

    /**
     * R on x86 Linux accumulates doubles in a long double with 64 significant bits.
     * Reproducing that rounding matters for ill-conditioned support-vector fits.
     */
    private static final class ExtendedSum {
        private double high;
        private double low;

        void add(double value) {
            double sum = high + value;
            double residual = Math.abs(high) >= Math.abs(value)
                    ? (high - sum) + value : (value - sum) + high;
            residual += low;
            high = sum + residual;
            low = (sum - high) + residual;
            if (high == 0.0 || !Double.isFinite(high)) return;

            int exponent = Math.getExponent(high);
            // Immediately below a power of two, the significand has one extra fractional bit.
            if (Math.abs(high) == Math.scalb(1.0, exponent) && Math.signum(low) == -Math.signum(high))
                exponent--;
            double unit = Math.scalb(1.0, exponent - 63);
            if (unit != 0.0) low = Math.rint(low / unit) * unit;
        }

        double value() {
            return high + low;
        }

        double dividedBy(long count) {
            double quotient = high / count;
            double remainder = Math.fma(-quotient, (double) count, high) + low;
            return quotient + remainder / count;
        }
    }
}
