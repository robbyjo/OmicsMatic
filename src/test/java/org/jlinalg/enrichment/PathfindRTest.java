/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.enrichment;

import java.util.List;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.enrichment.PathfindR.*;

class PathfindRTest {
    private static final List<String> PIN = IntStream.rangeClosed('A', 'T')
            .mapToObj(i -> String.valueOf((char) i)).toList();
    private static final Processed SIG = process(List.of(new Input("A", 0, .01),
            new Input("B", -1, .002), new Input("C", 1, .03), new Input("D", 1, .04)),
            PIN, .05, List.of());
    private static final Term T = new Term("T", "first", List.of("b", "X", "e", "a"));
    private static final Term U = new Term("U", "second", List.of("J", "K", "L", "M"));
    private static final List<Term> SETS = List.of(T, U);

    private static Network snw(double score, String... genes) {
        return new Network(score, List.of(genes));
    }

    private static Result analyze(List<Term> terms, List<List<Network>> runs,
                                  String adjustment, double threshold) {
        return run(SIG, PIN, terms, runs, 4, 4, -1, .02, adjustment, threshold);
    }

    @Test void thresholdDuplicatesAndFloorPrecedeUppercasePinMapping() {
        var rows = List.of(new Input("a", 1, 1e-14), new Input("A", 2, .05),
                new Input("b", -2, .001), new Input("b", -3, .001),
                new Input("C", 4, .0500001), new Input("a", -1, 0), new Input("OTHER", 2, 0));
        var result = process(rows, PIN, .05, List.of());
        assertEquals(6, result.significant());
        assertEquals(2, result.duplicate());
        assertEquals(2, result.floored());
        assertEquals(1, result.unmapped());
        assertEquals(List.of(new Gene("a", "a", -1, 1e-13), new Gene("b", "b", -2, .001),
                new Gene("A", "A", 2, .05)), result.genes());
    }

    @Test void aliasSelectionUsesLastUnoccupiedAliasAndInputOrder() {
        var aliases = List.of(new Alias("Old1", "gene"), new Alias("Old2", "gene"),
                new Alias("A", "gene"), new Alias("B", "gene"), new Alias("C", "gene"));
        var result = process(List.of(new Input("Old1", 1, .04), new Input("Old2", -1, .02),
                new Input("C", 0, .01), new Input("old1", 3, .03)), PIN, .05, aliases);
        assertEquals(1, result.unmapped());
        assertEquals(List.of(new Gene("C", "C", 0, .01), new Gene("Old2", "A", -1, .02),
                new Gene("Old1", "B", 1, .04)), result.genes());
    }

    @Test void typeSevenQuantileStrictThresholdAndMinimumSignificantCount() {
        var networks = List.of(snw(2, "A", "B"), snw(1, "B", "C"), snw(3, "A", "E"),
                snw(4, "a", "b"), snw(2, "a", "b"));
        var result = run(SIG, PIN, SETS, List.of(networks), 4, 4, .5, 0, "none", 1);
        assertEquals(List.of(false, false, false, true, false),
                result.filters().stream().map(Filter::retained).toList());
        assertEquals(2, result.filters().get(3).threshold());
        assertEquals(1, result.filters().get(2).hits());
        assertEquals(4, result.hits().get(0).network());
        var fractional = run(SIG, PIN, SETS, List.of(networks), 4, 4, .8, .51, "none", 1);
        assertEquals(3.2, fractional.filters().get(0).threshold(), 1e-14);
        assertTrue(fractional.hits().isEmpty());
        assertTrue(fractional.summary().isEmpty());
        assertTrue(fractional.filters().stream().noneMatch(Filter::retained));
    }

    @Test void usePinForTailAndAllSignificantGenesForFold() {
        var result = analyze(List.of(T,U,new Term("excluded", "too small", List.of("A","B"))),
                List.of(List.of(snw(1, "A", "E", "B"))), "bonferroni", 1);
        assertEquals(2, result.eligibleTerms());
        assertEquals(2, result.hits().size());
        var hit = result.hits().get(0);
        // X is outside the PIN. The only 3-of-3 draw is A, B, E out of choose(20,3).
        assertEquals(1.0 / 1140, hit.p(), 1e-15);
        assertEquals(2.0 / 1140, hit.adjP(), 1e-15);
        assertEquals((2.0 / 4) / (3.0 / 20), hit.fold());
        assertEquals(List.of("E"), hit.nonsig());
        assertEquals(1, result.hits().get(1).p());
        assertEquals(1, result.hits().get(1).adjP());
        var summary = result.summary().get(0);
        assertEquals(List.of("a"), summary.up());
        assertEquals(List.of("b"), summary.down());
    }

    @Test void supportDenominatorIncludesNetworksWithoutHitsAndMedianExcludesMissingIterations() {
        var result = analyze(SETS, List.of(
                List.of(snw(5, "A", "B", "C"), snw(6, "C", "D"), snw(8, "A", "B")),
                List.of(snw(1, "C", "D")), List.of(),
                List.of(snw(2, "A", "B", "E"))), "Bonferroni", .1);
        assertEquals(3, result.hits().size());
        assertEquals(52.0 / 1140, result.hits().get(0).p(), 1e-14);
        assertEquals(2, result.iterations().size());
        assertEquals(2.0 / 3, result.iterations().get(0).support());
        assertEquals(3, result.iterations().get(0).best().network());
        assertEquals(4, result.iterations().get(1).best().iteration());
        var summary = result.summary().get(0);
        assertEquals(2, summary.occurrence());
        assertEquals(5.0 / 6, summary.support(), 1e-14);
        assertEquals(2.0 / 1140, summary.lowestP(), 1e-14);
        assertEquals(6.0 / 190, summary.highestP(), 1e-14);
        assertEquals(List.of(), summary.nonsig());
    }

    @Test void rawVectorMultiplicityDiffersFromFoldAndPreservesAnnotationOrder() {
        var duplicated = new Term("duplicated", "mixed case", List.of("B", "a", "A", "E"));
        var result = analyze(List.of(duplicated), List.of(List.of(snw(1, "A", "b"))), "none", 1);
        var row = result.summary().get(0);
        assertEquals(6.0 / 190, row.lowestP(), 1e-14);
        assertEquals((2.0 / 4) / (3.0 / 20), row.fold());
        assertEquals(List.of("a", "A"), row.up());
    }

    @Test void adjustmentsIncludeZeroHitTermsAndPreserveTies() {
        var duplicate = new Term("A", "same membership", T.genes());
        var terms = List.of(T, U, duplicate);
        var runs = List.of(List.of(snw(1, "A", "B"), snw(2, "B", "A")));
        double p = 3.0 / 190;
        for (String method : List.of("none","bonferroni","holm","hochberg","BH","fdr","BY")) {
            var result = analyze(terms, runs, method, .05);
            double expected = switch (method) {
                case "bonferroni", "holm" -> 3 * p;
                case "hochberg" -> 2 * p;
                case "BH", "fdr" -> 1.5 * p;
                case "BY" -> 1.5 * (1 + .5 + 1.0 / 3) * p;
                default -> p;
            };
            assertEquals(List.of("T","A"), result.summary().stream().map(Summary::id).toList());
            for (var row : result.iterations()) {
                assertEquals(expected, row.best().adjP(), 1e-14);
                assertEquals(1, row.best().network());
            }
            assertEquals(2, analyze(terms, runs, method, result.summary().get(0).lowestP()).summary().size());
        }
    }

    @Test void emptyAndInvalidCasesRemainDistinct() {
        var runs = List.of(List.of(snw(1, "A", "B")));
        assertEquals(0, run(SIG, PIN, SETS, runs, 5, 300, -1, 0, "BH", 1).eligibleTerms());
        assertTrue(run(SIG, PIN, SETS, runs, 1, 300, 1, 0, "BH", 1).summary().isEmpty());
        assertThrows(IllegalArgumentException.class, () -> process(
                List.of(new Input("A", 1, .01),new Input("A", 2, .02)), PIN, .05, List.of()));
        assertThrows(IllegalArgumentException.class, () -> new Input("A", 1, Double.NaN));
        assertThrows(IllegalArgumentException.class, () -> snw(Double.POSITIVE_INFINITY, "A", "B"));
        assertThrows(IllegalArgumentException.class, () -> analyze(List.of(T,T), runs, "none", 1));
        assertThrows(IllegalArgumentException.class, () -> analyze(SETS, runs, "other", 1));
        assertThrows(IllegalArgumentException.class, () -> analyze(SETS, runs, "BH", 1.1));
        assertThrows(IllegalArgumentException.class, () -> run(SIG, PIN, SETS, runs, 4, 4, -.5, 0, "none", 1));
        var large = new Term("large", "oversized", IntStream.range(0,21).mapToObj(i -> "X" + i).toList());
        assertThrows(IllegalArgumentException.class,
                () -> run(SIG, PIN, List.of(large), runs, 1, 30, -1, 0, "BH", 1));
    }
}
