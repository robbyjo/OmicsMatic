/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

import org.apache.commons.math3.special.Erf;

/** Farh et al., Nature (2015), single-signal LD approximation. */
final class PicsModel {
    private PicsModel() {}

    static final double K = 6.4;
    record Tag(String id, double r2, double likelihood) {}
    record Member(Tag tag, double posterior, double cumulative, boolean credible) {}
    record Fit(List<Member> members, Set<String> credible, double mass, int underflows, boolean splitTie) {}

    static double likelihood(double leadScore, double r2) {
        // L = -log10(p).  The fitted spread uses |r|^k, not (r^2)^k.
        // At perfect LD the limiting tail weight is 1, including ties with the lead.
        if (r2 == 1) return 1;
        double varianceFactor = -Math.expm1((K / 2) * Math.log(r2));
        double z = 2 * Math.sqrt(leadScore) * (1 - r2) / Math.sqrt(varianceFactor);
        return Erf.erfc(z / Math.sqrt(2));
    }

    static Fit fit(String lead, double leadScore, Map<String,Double> rSquared,
                   boolean inclusive, double coverage) throws IOException {
        if (rSquared.getOrDefault(lead, -1.0) != 1)
            throw new IOException("Include a self-match with r2=1 for lead " + lead);
        var eligible = new ArrayList<Tag>();
        int zeros = 0;
        for (var entry : rSquared.entrySet()) {
            double r2 = entry.getValue();
            if (r2 < 0.5 || (!inclusive && r2 == 0.5)) continue;
            double weight = likelihood(leadScore, r2);
            if (!Double.isFinite(weight) || weight < 0 || weight > 1)
                throw new IOException("Invalid PICS weight for " + entry.getKey());
            if (weight == 0) zeros++;
            eligible.add(new Tag(entry.getKey(), r2, weight));
        }
        eligible.sort(Comparator.comparingDouble(Tag::likelihood).reversed()
            .thenComparing(t -> !t.id().equals(lead)).thenComparing(Tag::id));
        double total = eligible.stream().mapToDouble(Tag::likelihood).sum();
        var members = new ArrayList<Member>();
        var credible = new LinkedHashSet<String>();
        double sum = 0, correction = 0, mass = 0;
        for (var tag : eligible) {
            double posterior = tag.likelihood() / total;
            boolean selected = sum < coverage;
            double term = posterior - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
            if (selected) {
                credible.add(tag.id());
                mass = sum;
            }
            members.add(new Member(tag, posterior, sum, selected));
        }
        int k = credible.size();
        if (Math.abs(sum - 1) > 1e-12 || mass + 1e-12 < coverage)
            throw new IOException("PICS normalization failed for lead " + lead);
        boolean splitTie = k < members.size() && members.get(k - 1).posterior() == members.get(k).posterior();
        return new Fit(members, credible, mass, zeros, splitTie);
    }

    /** Squared Pearson correlation for two variants on the exact same sample IDs. */
    static double dosageR2(Map<String,Double> lead, Map<String,Double> tag, String label) throws IOException {
        if (lead.size() < 3 || !lead.keySet().equals(tag.keySet()))
            throw new IOException("Require at least three matching sample IDs for " + label);
        double a = lead.values().iterator().next(), b = tag.values().iterator().next();
        if (lead.values().stream().allMatch(x -> x == a) || tag.values().stream().allMatch(x -> x == b))
            throw new IOException("Constant dosage at " + label + " or its lead. Check cohort and MAF filters");
        double meanX = lead.values().stream().mapToDouble(Double::doubleValue).average().orElseThrow();
        double meanY = tag.values().stream().mapToDouble(Double::doubleValue).average().orElseThrow();
        double xx = 0, yy = 0, xy = 0;
        for (var entry : lead.entrySet()) {
            double x = entry.getValue() - meanX;
            double y = tag.get(entry.getKey()) - meanY;
            xx += x * x;
            yy += y * y;
            xy += x * y;
        }
        double r2 = xy * xy / (xx * yy);
        if (!Double.isFinite(r2) || r2 > 1 + 1e-12)
            throw new IOException("Invalid dosage correlation at " + label + ". Check variable dosages");
        return Math.min(1, r2);
    }
}
