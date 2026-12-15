/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.fitting.leastsquares.LeastSquaresBuilder;
import org.apache.commons.math3.fitting.leastsquares.LevenbergMarquardtOptimizer;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.apache.commons.math3.util.Pair;

final class MatlabNonlinearSolver {
    record Row(long row, double[] x, double y) {}
    record Result(double[] coefficients, double[] se, double[] predictions, double rss,
                  int df, int rank, int physicalRank, double condition, int iterations, int evaluations) {}

    private final List<Row> data;
    private final MatlabNonlinearFormula.Value model;
    private final boolean pulse;
    private double[] stepScales;

    MatlabNonlinearSolver(List<Row> data, MatlabNonlinearFormula.Value model, boolean pulse) {
        this.data = data;
        this.model = model;
        this.pulse = pulse;
    }

    private boolean positive(int i) { return pulse && i != 2; }

    private double[] physical(double[] internal) {
        double[] b = internal.clone();
        for (int i = 0; i < b.length; i++) if (positive(i)) b[i] = Math.exp(b[i]);
        return b;
    }

    private double[] predict(double[] internal) {
        double[] b = physical(internal), values = new double[data.size()];
        for (int i = 0; i < values.length; i++) values[i] = model.at(b,data.get(i).x);
        return values;
    }

    // Central differences in optimization coordinates; fall back to a one-sided
    // derivative at a formula domain boundary.
    private RealMatrix jacobian(double[] q, double[] fit) {
        double[][] j = new double[data.size()][q.length];
        double[] trial = q.clone();
        for (int k = 0; k < q.length; k++) {
            double h = Math.cbrt(Math.ulp(1.0)) * Math.max(stepScales[k],Math.abs(q[k]));
            trial[k] = q[k] + h; double[] hi = predict(trial);
            trial[k] = q[k] - h; double[] lo = predict(trial);
            trial[k] = q[k];
            for (int i = 0; i < data.size(); i++) {
                if (!Double.isFinite(hi[i])) j[i][k] = (fit[i]-lo[i])/h;
                else if (!Double.isFinite(lo[i])) j[i][k] = (hi[i]-fit[i])/h;
                else j[i][k] = (hi[i]-lo[i])/(2*h);
            }
        }
        return new Array2DRowRealMatrix(j,false);
    }

    Result fit(double[] initial, int maxIterations) throws IOException {
        double[] start = initial.clone();
        for (int i = 0; i < start.length; i++) {
            if (positive(i)) {
                if (start[i] <= 0) throw new IOException("Pulse tau, m and sigma must start positive");
                start[i] = Math.log(start[i]);
            }
        }
        stepScales = Arrays.stream(start).map(v -> pulse || v == 0 ? 1 : Math.abs(v)).toArray();
        if (Arrays.stream(predict(start)).anyMatch(v -> !Double.isFinite(v)))
            throw new IOException("A model value is nonfinite at the initial coefficients. Check the formula domain and --initial");
        var problem = new LeastSquaresBuilder().start(start).target(data.stream().mapToDouble(Row::y).toArray())
                .maxIterations(maxIterations).maxEvaluations(Math.multiplyExact(4,maxIterations))
                .model(point -> {
                    double[] q = point.toArray(), fit = predict(q);
                    return new Pair<>(new ArrayRealVector(fit,false),jacobian(q,fit));
                }).build();
        var optimum = new LevenbergMarquardtOptimizer().optimize(problem);
        double[] q = optimum.getPoint().toArray(), fit = predict(q), b = physical(q);
        double rss = 0;
        for (int i = 0; i < fit.length; i++) {
            double e = data.get(i).y-fit[i];
            rss += e*e;
        }
        if (!Double.isFinite(rss)) throw new IOException("Nonfinite residual sum of squares; inspect starting values and model domain");
        RealMatrix j = jacobian(q,fit);
        // Normalize columns before checking rank; coefficients may be in very different units.
        RealMatrix physicalJacobian = j.copy();
        for (int k = 0; k < b.length; k++)
            if (positive(k)) physicalJacobian.setColumnVector(k,j.getColumnVector(k).mapDivide(b[k]));
        int physicalRank = new SingularValueDecomposition(physicalJacobian).getRank();
        double[] scales = new double[b.length];
        for (int k = 0; k < scales.length; k++) {
            scales[k] = j.getColumnVector(k).getNorm();
            if (scales[k] > 0) j.setColumnVector(k,j.getColumnVector(k).mapDivide(scales[k]));
        }
        var svd = new SingularValueDecomposition(j);
        double[] s = svd.getSingularValues(), se = new double[b.length];
        int rank = (int)Arrays.stream(s).filter(v -> v > 1e-9*s[0]).count();
        int df = data.size()-rank;
        Arrays.fill(se,Double.NaN);
        if (rank == b.length && df > 0) {
            RealMatrix v = svd.getV();
            for (int k = 0; k < b.length; k++) {
                double norm = 0;
                for (int p = 0; p < b.length; p++) norm = Math.hypot(norm,v.getEntry(k,p)/s[p]);
                se[k] = (Math.sqrt(rss/df)*norm/scales[k]) * (positive(k) ? b[k] : 1);
            }
        }
        return new Result(b,se,fit,rss,df,rank,physicalRank,rank == b.length ? s[0]/s[s.length-1] : Double.POSITIVE_INFINITY,
                optimum.getIterations(),optimum.getEvaluations());
    }
}
