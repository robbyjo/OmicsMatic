/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** Direct oblimin with zero gamma, no Kaiser normalization and a unit-column transformation. */
record PsychOblimin(RealMatrix pattern, RealMatrix phi, List<String> labels, int iterations, double norm) {
    private record State(RealMatrix t, RealMatrix pattern, RealMatrix gradient, double loss) {}

    static PsychOblimin rotate(RealMatrix raw) throws IOException {
        int k = raw.getColumnDimension();
        RealMatrix a = raw.copy();
        for (int j = 0; j < k; j++) {
            if (Arrays.stream(a.getColumn(j)).sum() < 0)
                a.setColumnVector(j, a.getColumnVector(j).mapMultiply(-1));
        }
        var identity = MatrixUtils.createRealIdentityMatrix(k);
        if (k == 1) return new PsychOblimin(a, identity, List.of("ML1"), 0, 0);
        State current = evaluate(a, identity), previous = null;
        double alpha = 1;
        double[] losses = new double[10];
        for (int i = 0; i <= 2000; i++) {
            double s = current.gradient.getFrobeniusNorm();
            if (s < 1e-5) return oriented(current, i, s);
            if (i == 2000 || !Double.isFinite(s)) break;
            losses[i % losses.length] = current.loss;
            double upper = Arrays.stream(losses).max().orElseThrow();
            // Barzilai-Borwein step on the projected gradient with a nonmonotone line search.
            if (previous == null) alpha *= 2;
            else {
                RealMatrix step = current.t.subtract(previous.t);
                RealMatrix change = current.gradient.subtract(previous.gradient);
                if (change.getFrobeniusNorm() > 0) {
                    double dot = step.transpose().multiply(change).getTrace();
                    double size = step.getFrobeniusNorm();
                    alpha = Math.max(1e-10, Math.min(20, size * size / Math.abs(dot)));
                }
            }
            previous = current;
            for (int retry = 0; retry <= 10; retry++) {
                RealMatrix t = previous.t.subtract(previous.gradient.scalarMultiply(alpha));
                for (int j = 0; j < k; j++) t.setColumnVector(j, t.getColumnVector(j).unitVector());
                current = evaluate(a, t);
                if (upper - current.loss > 0.5 * s * s * alpha) break;
                alpha *= 0.5;
            }
        }
        throw new IOException("Oblimin rotation failed to converge. Check factor count and conditioning");
    }

    private static State evaluate(RealMatrix a, RealMatrix t) {
        RealMatrix inverse = new LUDecomposition(t).getSolver().getInverse();
        RealMatrix l = a.multiply(inverse.transpose());
        RealMatrix h = l.copy();
        double loss = 0;
        for (int i = 0; i < l.getRowDimension(); i++) {
            var row = l.getRowVector(i);
            double squares = row.dotProduct(row);
            for (int j = 0; j < l.getColumnDimension(); j++) {
                double x = row.getEntry(j);
                double slope = x * (squares - x * x);
                h.setEntry(i, j, slope);
                loss += x * slope;
            }
        }
        RealMatrix g = l.transpose().multiply(h).multiply(inverse).transpose().scalarMultiply(-1);
        for (int j = 0; j < t.getColumnDimension(); j++) {
            RealVector column = t.getColumnVector(j), gradient = g.getColumnVector(j);
            g.setColumnVector(j, gradient.subtract(column.mapMultiply(column.dotProduct(gradient))));
        }
        return new State(t, l, g, loss / 4);
    }

    private static PsychOblimin oriented(State state, int steps, double norm) {
        int k = state.t.getColumnDimension();
        var phi = state.t.transpose().multiply(state.t);
        var l = state.pattern;
        var contribution = phi.multiply(l.transpose()).multiply(l);
        Integer[] order = new Integer[k];
        for (int i = 0; i < k; i++) order[i] = i;
        Arrays.sort(order, Comparator.comparingDouble((Integer i) -> -contribution.getEntry(i, i)));
        var change = new Array2DRowRealMatrix(k, k);
        var labels = new ArrayList<String>();
        for (int i = 0; i < k; i++) {
            int j = order[i];
            change.setEntry(j, i, Arrays.stream(l.getColumn(j)).sum() < 0 ? -1 : 1);
            labels.add("ML" + (j + 1));
        }
        return new PsychOblimin(l.multiply(change), change.transpose().multiply(phi).multiply(change),
                labels, steps, norm);
    }
}
