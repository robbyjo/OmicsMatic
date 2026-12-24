/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import java.util.function.ToDoubleFunction;
import jdistlib.math.opt.Optimization;
import org.jlinalg.regression.RBfgs;

/**
 * Minimizes the negative expected log likelihood on the log-scale coordinates.
 * Follows R 4.6 stats::optim (stats/R/optim.R and stats/src/optim.c) and the
 * Nash variable-metric method used by R Core's vmmin (src/appl/optim.c).
 */
final class LineModelsOptim {
    private static final double RELATIVE = Math.sqrt(Math.ulp(1.0));
    private static final double DIFFERENCE = .001;

    private LineModelsOptim() {}

    static double[] minimize(double[] start, ToDoubleFunction<double[]> fn,
                             List<String> warnings) throws IOException {
        if (start.length==0) throw new IOException("Supply at least one initial log scale");
        for (double x:start)
            if (!Double.isFinite(x)) throw new IOException("Check the initial scales. Use positive finite values");
        if (start.length==1) return new double[]{commonScale(fn,warnings)};
        return separateScales(start.clone(),fn,warnings);
    }

    private static double commonScale(ToDoubleFunction<double[]> fn,List<String> warnings) throws IOException {
        // optim(method="Brent") passes reltol to optimize(), ignoring the starting point.
        double optimum=Optimization.optimize(x -> {
            double val=fn.applyAsDouble(new double[]{x});
            if (Double.isFinite(val)) return val;
            warn(warnings,"Brent replaced a nonfinite trial objective with a finite extreme. Check the input scales and standard errors.");
            return val==Double.NEGATIVE_INFINITY ? -Double.MAX_VALUE : Double.MAX_VALUE;
        }, Math.log(1e-6), Math.log(1e6), RELATIVE, 1000);
        if (!Double.isFinite(optimum) || !Double.isFinite(fn.applyAsDouble(new double[]{optimum})))
            throw new IOException("No finite common-scale objective. Check the heritability estimates and standard errors");
        return optimum;
    }

    private static void warn(List<String> warnings,String message) {
        if (!warnings.contains(message)) warnings.add(message);
    }

    private static double[] gradient(double[] point,ToDoubleFunction<double[]> fn) throws IOException {
        double[] shifted=point.clone(), result=new double[point.length];
        for (int i=0;i<point.length;i++) {
            shifted[i]=point[i]+DIFFERENCE;
            double plus=fn.applyAsDouble(shifted);
            shifted[i]=point[i]-DIFFERENCE;
            double minus=fn.applyAsDouble(shifted);
            shifted[i]=point[i];
            result[i]=(plus-minus)/(2*DIFFERENCE);
            if (!Double.isFinite(result[i]))
                throw new IOException("Nonfinite BFGS derivative for log scale "+(i+1)+". Check scales and standard errors");
        }
        return result;
    }

    private static double[] separateScales(double[] point,ToDoubleFunction<double[]> fn,
                                            List<String> warnings) throws IOException {
        var fit=RBfgs.minimize(point,fn,x -> gradient(x,fn));
        if (fit.status()!=0)
            warn(warnings,"BFGS reached 100 iterations in a scale update. Check the fitted scales and convergence before interpreting probabilities.");
        return fit.point();
    }
}
