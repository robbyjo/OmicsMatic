/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.List;
import jdistlib.F;
import static org.jlinalg.cli.ZcallCalibrationInput.*;

/** Four directional regressions and common-homozygote threshold inference in the authors' scripts. */
final class ZcallCalibrationModel {
    private ZcallCalibrationModel() {}

    // The Python 2 and R scripts exchange TSVs. Python 2 str(float) uses 12 significant digits.
    static final MathContext PY = new MathContext(12, RoundingMode.HALF_EVEN);
    static final MathContext R = new MathContext(15, RoundingMode.HALF_EVEN);
    static double round(double x, MathContext precision) {
        return Double.isFinite(x) && x != 0 ? BigDecimal.valueOf(x).round(precision).doubleValue() : x;
    }

    /** findMeanSD uses sample count as MAF/HWE denominator for reports; calibrateZ uses called count. */
    static boolean common(Site s, int total, boolean reportTraining) {
        int aa = s.aa().n(), bb = s.bb().n(), called = s.called();
        if (aa < 10 || bb < 10 || (double) called / total < 0.99) return false;
        int n = reportTraining ? total : called;
        double q = (s.ab() + 2.0 * Math.min(aa, bb)) / (2.0 * n);
        if (q < 0.05) return false;
        double p = 1 - q;
        double major = p*p*n, hetero = 2*p*q*n, minor = q*q*n;
        double chi = square(Math.max(aa,bb)-major)/major + square(s.ab()-hetero)/hetero
                + square(Math.min(aa,bb)-minor)/minor;
        return chi <= 19.5;
    }

    private static double square(double x) { return x*x; }

    record Training(double x, double y, double sx, double sy, int minor, int common) {
        static Training of(Site site) {
            var aa = site.aa(); var bb = site.bb();
            var a = aa.x() >= aa.y() ? aa : bb;
            var b = aa.x() >= aa.y() ? bb : aa;
            return new Training(round(b.x(),PY), round(a.y(),PY), round(b.sx(),PY), round(a.sy(),PY),
                    Math.min(aa.n(),bb.n()), Math.max(aa.n(),bb.n()));
        }

        double axis(int axis) {
            return switch (axis) { case 0 -> x; case 1 -> y; case 2 -> sx; case 3 -> sy;
                default -> throw new IllegalArgumentException("Unknown regression axis"); };
        }

        double weight(int model, boolean weighted) {
            if (!weighted) return 1;
            return model == 2 ? minor : 1/Math.sqrt(1.0/minor + 1.0/common);
        }
    }

    static final String[] NAMES = {"meanY~meanX", "meanX~meanY", "sdY~sdX", "sdX~sdY"};
    record Fit(double intercept, double slope, double interceptP, double slopeP) {
        double predict(double x) { return intercept + slope*x; }
    }

    static Fit[] models(List<Training> rows, boolean weighted) throws IOException {
        if (rows.size() < 3) throw new IOException("zCall requires at least three usable common markers with AA and BB clusters; supply a larger calibration panel");
        Fit[] out = new Fit[4];
        for (int i=0; i<4; i++) out[i]=fit(rows, i, weighted);
        return out;
    }

    private static Fit fit(List<Training> rows, int model, boolean weighted) throws IOException {
        int predictor = model, response = model ^ 1;
        double total=0, sx=0, sy=0;
        for (var row : rows) {
            double wt=row.weight(model, weighted);
            total+=wt;
            sx+=wt*row.axis(predictor);
            sy+=wt*row.axis(response);
        }
        double mx=sx/total, my=sy/total, xx=0, xy=0;
        for (var row : rows) {
            double dx=row.axis(predictor)-mx, dy=row.axis(response)-my, wt=row.weight(model,weighted);
            xx+=wt*dx*dx;
            xy+=wt*dx*dy;
        }
        if (!(xx > 1e-14 * total * mx * mx) || !Double.isFinite(xy)) throw new IOException("Unestimable zCall model " + NAMES[model]
                + "; supply variable, finite cluster statistics from a larger panel");
        double slope=xy/xx, intercept=my-slope*mx, residual=0;
        for (var row : rows) {
            double error = row.axis(response) - (intercept+slope*row.axis(predictor));
            residual+=row.weight(model,weighted)*error*error;
        }
        int df=rows.size()-2;
        double variance=residual/df;
        double p0=pValue(intercept, variance*(1/total+mx*mx/xx),df);
        double p1=pValue(slope, variance/xx,df);
        return new Fit(round(intercept,R), round(slope,R), p0, p1);
    }

    private static double pValue(double coefficient,double variance,int df) {
        if (variance==0) return coefficient==0 ? Double.NaN : 0;
        return F.cumulative(coefficient*coefficient/variance,1,df,false,false);
    }

    record Limit(double tx, double ty) {}

    static Limit threshold(Site s, Fit[] fits, int z, double minIntensity) {
        boolean majorA = s.aa().n() >= s.bb().n();
        Homo h = majorA ? s.aa() : s.bb();
        if (h.n() < 3 || (majorA ? h.x() : h.y()) < minIntensity) return null;
        double tx, ty;
        if (majorA) {
            ty = h.y() + z*h.sy();
            tx = fits[1].predict(h.y()) + z*fits[3].predict(h.sy());
        } else {
            tx = h.x() + z*h.sx();
            ty = fits[0].predict(h.x()) + z*fits[2].predict(h.sx());
        }
        return Double.isFinite(tx) && Double.isFinite(ty) ? new Limit(round(tx,PY),round(ty,PY)) : null;
    }
}
