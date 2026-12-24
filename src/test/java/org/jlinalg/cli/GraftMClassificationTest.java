/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.util.List;
import java.util.Map;
import org.jlinalg.cli.GraftMClassification.Call;
import org.jlinalg.cli.GraftMClassification.Hit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class GraftMClassificationTest {
    private static final Map<String, List<String>> LABELS = Map.of(
            "x", List.of("Root", "A", "Left"),
            "y", List.of("Root", "A", "Right"),
            "z", List.of("Root", "B", "Other"),
            "short", List.of("Root", "A"));

    private static void check(Call result, List<String> labels, int unknown, double... confidence) {
        assertEquals(labels, result.lineage());
        assertEquals(unknown, result.unknown());
        assertEquals(confidence.length, result.confidence().size());
        for (int i = 0; i < confidence.length; i++)
            assertEquals(confidence[i], result.confidence().get(i), 1e-14, "depth " + i);
    }

    @Test void repeatedIdUsesCombinedRawWeightAtInclusiveSingleIdBoundary() {
        var hits = List.of(new Hit("x", 0.25), new Hit(null, 0.25), new Hit("x", 0.5));
        check(GraftMClassification.assign(LABELS, hits, 0.9, false),
                LABELS.get("x"), 1, 0.75, 0.75, 0.75);
    }

    @Test void singleIdBelowBoundaryFailsEvenInResolveMode() {
        var hits = List.of(new Hit("x", Math.nextDown(0.75)), new Hit("absent", 0.25));
        assertThrows(IllegalArgumentException.class,
                () -> GraftMClassification.assign(LABELS, hits, 0, true));
    }

    @Test void countsEveryUnknownAndNormalizesOnlyKnownHits() {
        var hits = List.of(new Hit("absent", 0.125), new Hit("x", 0.125), new Hit("absent", 0.125),
                new Hit("x", 0.25), new Hit(null, 0.25), new Hit("z", 0.125));
        check(GraftMClassification.assign(LABELS, hits, 0.5, false),
                LABELS.get("x"), 3, 1, 0.75, 0.75);
    }

    @Test void strictCutoffDropsChildrenAtThresholdButPreservesTheirSharedParent() {
        var hits = List.of(new Hit("x", 0.5), new Hit("y", 0.5));
        check(GraftMClassification.assign(LABELS, hits, 0.5, false),
                List.of("Root", "A"), 0, 1, 1);
        check(GraftMClassification.assign(LABELS, hits, Math.nextDown(0.5), false),
                LABELS.get("y"), 0, 1, 1, 0.5);
    }

    @Test void lexicographicallyLargerTiedLabelWinsInEitherInputOrder() {
        for (var hits : List.of(List.of(new Hit("x", 0.5), new Hit("y", 0.5)),
                List.of(new Hit("y", 0.5), new Hit("x", 0.5)))) {
            check(GraftMClassification.assign(LABELS, hits, 0.25, false),
                    LABELS.get("y"), 0, 1, 1, 0.5);
            check(GraftMClassification.assign(LABELS, hits, 0.9, true),
                    LABELS.get("y"), 0, 1, 1, 0.5);
        }
    }

    @Test void onlyResolveModeRequiresAnAlreadySelectedParent() {
        var hits = List.of(new Hit("z", 0.4375), new Hit("x", 0.3125), new Hit("y", 0.25));
        // A has the highest combined weight, but the strongest individual child belongs to B.
        check(GraftMClassification.assign(LABELS, hits, 0.4, false),
                List.of("Root", "A", "Other"), 0, 1, 0.5625, 0.4375);
        check(GraftMClassification.assign(LABELS, hits, 0.9, true),
                LABELS.get("x"), 0, 1, 0.5625, 0.3125);
    }

    @Test void truncatedLineageDoesNotRenormalizeTheRemainingDepth() {
        var hits = List.of(new Hit("short", 0.625), new Hit("x", 0.375));
        check(GraftMClassification.assign(LABELS, hits, 0.25, false),
                LABELS.get("x"), 0, 1, 1, 0.375);
        check(GraftMClassification.assign(LABELS, hits, 0.375, false),
                LABELS.get("short"), 0, 1, 1);
    }

    @Test void resolutionStopsWhenNoRemainingChildHasASelectedParent() {
        var hits = List.of(new Hit("short", 0.625), new Hit("z", 0.375));
        check(GraftMClassification.assign(LABELS, hits, 0, true),
                LABELS.get("short"), 0, 1, 0.625);
    }

    @Test void cutoffCanLeaveNoAssignment() {
        var hits = List.of(new Hit("x", 0.5), new Hit("z", 0.5));
        assertThrows(IllegalArgumentException.class,
                () -> GraftMClassification.assign(LABELS, hits, 1, false));
    }

    @Test void requiresKnownTaxonomyAndPositiveKnownWeight() {
        assertThrows(IllegalArgumentException.class,
                () -> GraftMClassification.assign(LABELS, List.of(), 0.5, false));
        assertThrows(IllegalArgumentException.class, () -> GraftMClassification.assign(
                LABELS, List.of(new Hit(null, 0.5), new Hit("absent", 0.5)), 0.5, false));
        assertThrows(IllegalArgumentException.class, () -> GraftMClassification.assign(
                LABELS, List.of(new Hit("x", 0), new Hit("z", 0), new Hit("absent", 1)), 0.5, true));
    }

    @ParameterizedTest
    @ValueSource(doubles = {-0.125, Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY})
    void rejectsInvalidWeights(double weight) {
        assertThrows(IllegalArgumentException.class, () -> GraftMClassification.assign(
                LABELS, List.of(new Hit("x", 0.75), new Hit("z", weight)), 0.5, false));
    }

    @ParameterizedTest
    @ValueSource(doubles = {-0.01, 1.01, Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY})
    void rejectsInvalidCutoffs(double cutoff) {
        assertThrows(IllegalArgumentException.class, () -> GraftMClassification.assign(
                LABELS, List.of(new Hit("x", 0.875), new Hit("y", 0.125)), cutoff, false));
    }
}
