/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.*;

/** R010 lead screening within one locus and phenotype. P thresholds are deliberately asymmetric. */
public final class JointLeadSelection {
    private JointLeadSelection() {}

    public static final double JOINT_P = 5e-8;
    public static final double MARGINAL_LOG_P = 7.3;
    public static final double LD_SQUARED = .25;

    public record Decision(boolean marginal, boolean joint, boolean direction, boolean magnitude) {
        public boolean keep() { return marginal && joint && direction && magnitude; }
    }

    /** Selection uses the raw joint probability from the initial joint fit. */
    public static Decision select(double marginalBeta, double marginalLogP, double jointBeta, double jointP) {
        if (!(jointP >= 0 && jointP <= 1)) throw new IllegalArgumentException("Joint P must be in [0,1]");
        return decide(marginalBeta,marginalLogP,jointBeta,jointP < JOINT_P);
    }

    /** A descriptive comparison on published refit values. Positive infinity encodes P underflow. */
    public static Decision review(double marginalBeta, double marginalLogP, double jointBeta, double jointLogP) {
        if (!(jointLogP >= 0)) throw new IllegalArgumentException("Expected nonnegative joint -log10(P)");
        return decide(marginalBeta,marginalLogP,jointBeta,jointLogP > -Math.log10(JOINT_P));
    }

    private static Decision decide(double beta, double logP, double estimate, boolean significant) {
        if (!Double.isFinite(beta) || !Double.isFinite(estimate) || !(logP >= 0))
            throw new IllegalArgumentException("Check finite coefficients and nonnegative marginal -log10(P)");
        double a = Math.abs(beta), change = .25 * a, b = Math.abs(estimate);
        return new Decision(logP > MARGINAL_LOG_P,significant,Math.signum(beta) == Math.signum(estimate),
                b > a - change && b < a + change);
    }

    public record Assignment(int cs, double pip) {
        public Assignment {
            if ((cs < 1 && cs != -1) || !(pip >= 0 && pip <= 1))
                throw new IllegalArgumentException("Use -1 or a positive set and a PIP in [0,1]");
        }
    }

    /** The first positional maximum wins a PIP tie. Set numbers can be nonconsecutive. */
    public record Scan(int effects, List<Assignment> assignments, Map<Integer,Integer> leads,
                       double maxR2, int tiedSets) {
        public Scan {
            assignments = List.copyOf(assignments);
            leads = Collections.unmodifiableMap(new TreeMap<>(leads));
        }
        public boolean eligible() { return !leads.isEmpty() && maxR2 < LD_SQUARED; }
    }

    /** Position indices are zero based. The caller supplies one flattened summary.susie partition. */
    public static Scan scan(int effects, List<Assignment> vars, double[][] ld) {
        if (effects < 2 || effects > 10 || vars.size() != ld.length || vars.isEmpty())
            throw new IllegalArgumentException("Check L and the lengths of the SuSiE and LD inputs");
        Map<Integer,Integer> top = new TreeMap<>();
        Set<Integer> ties = new HashSet<>();
        for (int i = 0; i < vars.size(); i++) {
            Assignment a = vars.get(i);
            if (ld[i].length != vars.size() || a.cs() > effects)
                throw new IllegalArgumentException("Check LD dimensions and set indices for L=" + effects);
            if (a.cs() == -1) continue;
            Integer j = top.get(a.cs());
            if (j == null || a.pip() > vars.get(j).pip()) {
                top.put(a.cs(),i);
                ties.remove(a.cs());
            } else if (a.pip() == vars.get(j).pip()) ties.add(a.cs());
        }
        double max = 0;
        for (int i : top.values()) for (int j : top.values()) if (i < j) {
            double r = ld[i][j];
            if (!(Math.abs(r) <= 1) || r != ld[j][i])
                throw new IllegalArgumentException("Invalid lead LD at " + (i+1) + ", " + (j+1));
            max = Math.max(max,r*r);
        }
        return new Scan(effects,vars,top,max,ties.size());
    }
}
