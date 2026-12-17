/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** Per-signal credible sets from the SNP posterior conditional on the shared-signal hypothesis H4. */
final class ColocSignalSnps {
    private ColocSignalSnps() {}

    record Snp(String id, double posterior) {}
    record Ranked(Snp snp, int rank, double cumulative, boolean included) {}

    /**
     * Rank every SNP by decreasing conditional probability using one-based ordinal ranks.
     * Preserve input order within ties. Include the first SNP reaching the requested coverage
     * and every SNP tied at that boundary. The set can therefore exceed the target coverage.
     * Cumulative sums retain the supplied mass without normalization or multiplication by H4.
     *
     * @throws IllegalArgumentException if IDs or probabilities are invalid, coverage is outside
     *         (0,1), or the supplied mass falls short of the requested coverage
     */
    static List<Ranked> rank(List<Snp> values, double coverage) {
        if (!(coverage > 0 && coverage < 1))
            throw new IllegalArgumentException("Supply a finite credible-set coverage strictly between 0 and 1");
        if (values == null)
            throw new IllegalArgumentException("Supply a conditional SNP posterior distribution");

        var ordered = new ArrayList<>(values);
        var seen = new HashSet<String>();
        double[] probabilities = new double[ordered.size()];
        for (int i = 0; i < ordered.size(); i++) {
            Snp snp = ordered.get(i);
            if (snp == null || snp.id() == null || snp.id().isBlank() || snp.id().equals("null")
                    || snp.id().codePoints().anyMatch(c -> Character.isISOControl(c)
                    || Character.isWhitespace(c) || Character.isSpaceChar(c)))
                throw new IllegalArgumentException("Supply a nonblank SNP ID without whitespace, controls or the reserved name null");
            if (!seen.add(snp.id()))
                throw new IllegalArgumentException("Duplicate SNP ID " + snp.id());
            probabilities[i] = snp.posterior();
        }
        ColocSignalRanking.validateProbabilities(probabilities);
        // Treat both signed zeros as equal so a stable sort preserves their order too.
        ordered.sort((a, b) -> a.posterior() == b.posterior() ? 0 : Double.compare(b.posterior(), a.posterior()));

        var result = new ArrayList<Ranked>(ordered.size());
        double sum = 0, correction = 0, cutoff = Double.NaN;
        for (Snp snp : ordered) {
            double p = snp.posterior();
            double next = sum + p;
            // Neumaier compensation recovers low-order mass after a large leading SNP.
            correction += sum >= p ? (sum - next) + p : (p - next) + sum;
            sum = next;
            double cumulative = sum + correction;
            boolean included = Double.isNaN(cutoff) || p == cutoff;
            if (Double.isNaN(cutoff) && cumulative >= coverage) cutoff = p;
            result.add(new Ranked(snp, result.size() + 1, cumulative, included));
        }
        if (Double.isNaN(cutoff))
            throw new IllegalArgumentException("The conditional SNP posterior mass is below the requested coverage");
        return List.copyOf(result);
    }
}
