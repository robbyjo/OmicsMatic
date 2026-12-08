/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** STAR-Fusion 1.10.1 FusionEM on a supplied set of candidate breakpoint isoforms. */
final class StarFusionEm {
    private StarFusionEm() {}

    record Hit(int candidate, boolean junction) {}
    record Fit(double[] junction, double[] spanning, long fragments, int classes,
               int iterations, double logLikelihood, boolean converged) {}

    private static final class EquivalenceClass {
        final List<Integer> candidates;
        final long[] junction;
        long fragments;

        EquivalenceClass(List<Integer> candidates) {
            this.candidates = candidates;
            junction = new long[candidates.size()];
        }

        double totalExpression(double[] expression) {
            double sum = 0;
            for (int id : candidates) sum += expression[id];
            return sum;
        }
    }

    private static double likelihood(Collection<EquivalenceClass> classes, double[] expression) throws IOException {
        double value = 0;
        for (var group : classes) {
            double sum = group.totalExpression(expression);
            if (!(sum > 0) || !Double.isFinite(sum)) throw new IOException("Undefined EM likelihood for an observed fragment class");
            value += group.fragments * Math.log(sum);
        }
        return value;
    }

    static Fit estimate(int candidates, Collection<List<Hit>> fragments) throws IOException {
        Map<List<Integer>,EquivalenceClass> classes = new LinkedHashMap<>();
        for (List<Hit> hits : fragments) {
            // The caller appends hits once per candidate, in input-row order.
            List<Integer> ids = hits.stream().map(Hit::candidate).toList();
            EquivalenceClass group = classes.computeIfAbsent(ids, EquivalenceClass::new);
            group.fragments++;
            for (int j = 0; j < hits.size(); j++) if (hits.get(j).junction) group.junction[j]++;
        }
        int total = fragments.size();
        double[] expression = new double[candidates], counts = new double[candidates];
        double[] junction = new double[candidates], spanning = new double[candidates];
        if (total == 0) return new Fit(junction, spanning, 0, 0, 0, 0, true);
        for (var group : classes.values()) {
            double initial = (double)group.fragments / group.candidates.size();
            for (int id : group.candidates) counts[id] += initial;
        }
        for (int id = 0; id < candidates; id++) expression[id] = counts[id] / total;
        double logLikelihood = likelihood(classes.values(), expression);
        int iteration = 0;
        boolean converged = false;
        // The original increments inside a loop whose starting counter is <= 1000.
        while (iteration < 1001) {
            iteration++;
            Arrays.fill(counts, 0);
            for (var group : classes.values()) {
                double sum = group.totalExpression(expression);
                for (int id : group.candidates) counts[id] += group.fragments * (expression[id] / sum);
            }
            for (int id = 0; id < candidates; id++) expression[id] = counts[id] / total;
            double next = likelihood(classes.values(), expression);
            converged = next - logLikelihood < 1e-4;
            logLikelihood = next;
            if (converged) break;
        }
        for (var group : classes.values()) {
            double sum = group.totalExpression(expression);
            for (int j = 0; j < group.candidates.size(); j++) {
                int id = group.candidates.get(j);
                double weight = expression[id] / sum;
                junction[id] += weight * group.junction[j];
                spanning[id] += weight * (group.fragments - group.junction[j]);
            }
        }
        return new Fit(junction, spanning, total, classes.size(), iteration, logLikelihood, converged);
    }
}
