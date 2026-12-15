/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import org.apache.commons.math3.linear.*;

/** One-based MATLAB pixel centers. Fit the moving-to-fixed map, resample by inverse lookup. */
final class RoiMatchTransform {
    record Point(double x, double y, double u, double v) {}
    final RealMatrix forward;
    final double rms;
    private final double[][] inverse;

    private RoiMatchTransform(RealMatrix transform, List<Point> points) throws IOException {
        forward = transform;
        var solver = new LUDecomposition(transform, 1e-13).getSolver();
        if (!solver.isNonSingular()) throw new IOException("Singular registration. Check landmark geometry");
        inverse = solver.getInverse().getData();
        double sum = 0;
        for (Point p : points) {
            double[] mapped = transform.operate(new double[]{p.x, p.y, 1});
            double dx = mapped[0] / mapped[2] - p.u, dy = mapped[1] / mapped[2] - p.v;
            sum += dx*dx + dy*dy;
        }
        rms = points.isEmpty() ? 0 : Math.sqrt(sum / points.size());
        if (!Double.isFinite(rms)) throw new IOException("Undefined transform at a control point");
    }

    private static RealMatrix normalize(List<Point> ps, boolean target) throws IOException {
        double x = 0, y = 0;
        for (Point p : ps) {
            x += target ? p.u : p.x;
            y += target ? p.v : p.y;
        }
        x /= ps.size();
        y /= ps.size();
        double dist = 0;
        for (Point p : ps) dist += Math.hypot((target ? p.u : p.x)-x,(target ? p.v : p.y)-y);
        if (!(dist > 0)) throw new IOException("Coincident control points");
        double k = Math.sqrt(2) * ps.size() / dist;
        return MatrixUtils.createRealMatrix(new double[][]{{k,0,-x*k},{0,k,-y*k},{0,0,1}});
    }

    static RoiMatchTransform fit(String mode, List<Point> ps) throws IOException {
        if (mode.equals("registered")) return new RoiMatchTransform(MatrixUtils.createRealIdentityMatrix(3), ps);
        boolean projective = mode.equals("projective");
        if (ps.size() < (projective ? 4 : 3))
            throw new IOException("Supply at least " + (projective ? 4 : 3) + " non-collinear control pairs per session");
        // For the projective case solve the inverse pixel map directly. The overdetermined
        // moving-to-fixed regression and inversion need not minimize the same residuals.
        RealMatrix a = normalize(ps,projective), b = normalize(ps,!projective);
        double[][] design = new double[projective ? 2*ps.size() : ps.size()][];
        double[][] target = new double[design.length][];
        for (int i = 0; i < ps.size(); i++) {
            Point p = ps.get(i);
            double[] moving = {p.x,p.y,1}, fixed = {p.u,p.v,1};
            double[] s = a.operate(projective ? fixed : moving);
            double[] t = b.operate(projective ? moving : fixed);
            double x = s[0], y = s[1], u = t[0], v = t[1];
            if (projective) {
                design[2*i] = new double[]{x,y,1,0,0,0,-u*x,-u*y};
                design[2*i+1] = new double[]{0,0,0,x,y,1,-v*x,-v*y};
                target[2*i] = new double[]{u};
                target[2*i+1] = new double[]{v};
            } else {
                design[i] = s;
                target[i] = new double[]{u,v};
            }
        }
        var svd = new SingularValueDecomposition(MatrixUtils.createRealMatrix(design));
        if (svd.getRank() < (projective ? 8 : 3))
            throw new IOException("Degenerate control points. Choose independent landmarks across the image");
        RealMatrix h = MatrixUtils.createRealIdentityMatrix(3);
        RealMatrix f = svd.getSolver().solve(MatrixUtils.createRealMatrix(target));
        if (projective) {
            for (int k=0; k<8; ++k) h.setEntry(k/3,k%3,f.getEntry(k,0));
        } else {
            h.setSubMatrix(f.transpose().getData(),0,0);
        }
        h = MatrixUtils.inverse(b).multiply(h).multiply(a);
        if (projective) h = MatrixUtils.inverse(h);
        if (Math.abs(h.getEntry(2,2)) > 1e-12) h = h.scalarMultiply(1/h.getEntry(2,2));
        return new RoiMatchTransform(h,ps);
    }

    int[] register(int[] moving, int width, int height, int cols, int rows) {
        int[] fixed = new int[Math.multiplyExact(cols,rows)];
        double[][] m = inverse;
        for (int y=1; y<=rows; y++) for (int x=1; x<=cols; x++) {
            double w = m[2][0]*x + m[2][1]*y + m[2][2];
            if (w == 0) continue;
            long u = Math.round((m[0][0]*x + m[0][1]*y + m[0][2])/w);
            long v = Math.round((m[1][0]*x + m[1][1]*y + m[1][2])/w);
            if (u>=1 && v>=1 && u<=width && v<=height)
                fixed[(y-1)*cols+x-1] = moving[((int)v-1)*width+(int)u-1];
        }
        return fixed;
    }
}
