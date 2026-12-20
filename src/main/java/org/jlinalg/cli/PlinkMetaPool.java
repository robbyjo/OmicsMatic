/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import org.jlinalg.cli.PlinkMetaSort.Row;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.jlinalg.meta.PlinkMetaAnalysis;

/** Consume a sorted variant at a time. The first usable study sets the effect allele. */
final class PlinkMetaPool {
    private final List<PlinkMetaInputs> inputs;
    private final boolean mapped, old, odds, reportAll, perStudy;
    private final TableWriter results, issues;
    private final Map<String,Long> reasons = new TreeMap<>();
    private final double[] beta, se;
    private final int[] participant;
    private Row key, anchor;
    private int occupied = -1, count;
    private long emitted, swaps, withheld, empty;

    PlinkMetaPool(List<PlinkMetaInputs> inputs, String profile, boolean odds, boolean reportAll,
                  boolean perStudy, TableWriter results, TableWriter issues) {
        this.inputs = inputs;
        this.mapped = profile.equals("1.9.2");
        this.old = profile.equals("1.90b6.21");
        this.odds = odds;
        this.reportAll = reportAll;
        this.perStudy = perStudy;
        this.results = results;
        this.issues = issues;
        this.beta = new double[inputs.size()];
        this.se = new double[inputs.size()];
        this.participant = new int[inputs.size()];
    }

    private static boolean samePosition(Row a, Row b) {
        return a.chrom() == b.chrom() && a.pos() == b.pos();
    }

    private void issue(Row r, String reason) throws IOException {
        reasons.merge(reason, 1L, Long::sum);
        issues.printRecord(inputs.get(r.study()).name(), r.line(), r.id(), r.chrom(), r.pos(), reason);
    }

    void accept(Row r) throws IOException {
        if (key == null || !r.id().equals(key.id()) || (mapped && !samePosition(key, r))) {
            emit();
            key = r;
            anchor = null;
            count = 0;
            occupied = -1;
        }
        if (occupied == r.study()) {
            issue(r, "DUPLICATE");
            return;
        }
        // Earlier releases consume the first occurrence even if it fails QC.
        if (!mapped) occupied = r.study();
        if (!Double.isFinite(r.beta())) {
            issue(r, "BAD_ES");
            return;
        }
        if (old && r.se() == 0)
            throw new IOException("Zero SE for " + r.id() + " in " + inputs.get(r.study()).name()
                    + " line " + r.line() + " would permit undefined 2020 estimates. Supply positive SE");
        if (!Double.isFinite(r.se()) || r.se() <= 0) {
            issue(r, "BAD_SE");
            return;
        }
        if (anchor == null) anchor = r;
        boolean reverse = anchor.a1().equals(r.a2()) && anchor.a2().equals(r.a1());
        if (!reverse && (!anchor.a1().equals(r.a1()) || !anchor.a2().equals(r.a2()))) {
            issue(r, "ALLELE_MISMATCH");
            return;
        }
        if (!samePosition(anchor, r)) issue(r, "POSITION_CONFLICT");
        if (reverse) swaps++;
        occupied = r.study();
        participant[count] = r.study();
        beta[count] = reverse ? -r.beta() : r.beta();
        se[count++] = r.se();
    }

    private double effect(double b) throws IOException {
        if (!odds) return b;
        double or = Math.exp(b);
        if (!(or > 0) || !Double.isFinite(or))
            throw new IOException("Cannot represent odds ratio at " + anchor.id() + ". Check effect scale");
        return or;
    }

    private void emit() throws IOException {
        if (key == null) return;
        if (count == 0) { empty++; return; }
        if (count == 1 && !reportAll) { withheld++; return; }
        PlinkMetaAnalysis.Result r;
        try {
            r = PlinkMetaAnalysis.combine(Arrays.copyOf(beta, count), Arrays.copyOf(se, count));
        } catch (IllegalArgumentException | ArithmeticException ex) {
            throw new IOException("Check effect and SE at " + anchor.id() + ". " + ex.getMessage(), ex);
        }
        var fields = new ArrayList<Object>();
        fields.addAll(List.of(anchor.chrom(), anchor.pos(), anchor.id(), anchor.a1(), anchor.a2(), count,
                r.fixedP(), r.randomP(), effect(r.fixedBeta()), effect(r.randomBeta()),
                count == 1 ? "NA" : r.qP(), count == 1 ? "NA" : r.iSquaredPct()));
        if (perStudy) {
            int j = 0;
            for (int i = 0; i < inputs.size(); i++) {
                if (j < count && participant[j] == i) fields.add(effect(beta[j++]));
                else fields.add("NA");
            }
        }
        fields.addAll(List.of(r.fixedSe(), r.randomSe(), r.fixedZ(), r.randomZ(),
                count == 1 ? "NA" : r.q(), count == 1 ? "NA" : r.tau2()));
        results.printRecord(fields.toArray());
        emitted++;
    }

    void finish(Map<String,Object> manifest, List<String> warnings) throws IOException {
        emit();
        manifest.put("reported_variants", emitted);
        manifest.put("withheld_singletons", withheld);
        manifest.put("no_usable_studies", empty);
        manifest.put("allele_swaps", swaps);
        manifest.put("issues", reasons);
        if (emitted == 0) throw new IOException("No reportable variants. Check study overlap, allele pairs and positive SE. "
                + "Withheld singletons " + withheld + ". Issues " + reasons);
        if (!reasons.isEmpty()) warnings.add("WARNING. Review issues.tsv " + reasons
                + ". Check duplicate IDs, study coordinates, alleles, effects and SE. "
                + "POSITION_CONFLICT rows remain pooled under historical ID matching. Other listed rows were excluded.");
    }
}
