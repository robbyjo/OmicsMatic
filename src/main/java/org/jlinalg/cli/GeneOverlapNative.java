package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import jdistlib.HyperGeometric;
import org.jlinalg.genetics.FumaFisherExact;

/** Pairwise computations on character identifiers, after R's unique() and NA removal. */
final class GeneOverlapNative {
    private GeneOverlapNative() { }

    static final class GeneSet {
        private final Set<String> lookup;
        private final List<String> ids;

        private GeneSet(LinkedHashSet<String> unique) {
            lookup = Collections.unmodifiableSet(unique);
            ids = List.copyOf(unique);
        }

        List<String> ids() { return ids; }
    }

    record Result(int genomeSize, int sizeA, int sizeB, List<String> intersection,
                  List<String> union, int neither, int onlyA, int onlyB, int both,
                  double jaccard, double oddsRatio, double pValue) { }

    /** A null list represents R NULL. A null member represents NA_character_. */
    static GeneSet prepare(List<String> input) {
        LinkedHashSet<String> unique = new LinkedHashSet<>();
        if (input != null) {
            for (String id : input) {
                if (id != null) unique.add(id);
            }
        }
        return new GeneSet(unique);
    }

    static Result test(GeneSet a, GeneSet b, int genomeSize) {
        List<String> intersection = new ArrayList<>();
        for (String id : a.ids) {
            if (b.lookup.contains(id)) intersection.add(id);
        }
        List<String> union = new ArrayList<>(a.ids);
        for (String id : b.ids) {
            if (!a.lookup.contains(id)) union.add(id);
        }
        if (union.size() > genomeSize) {
            throw new IllegalArgumentException("Union must not be larger than genome size");
        }
        int both = intersection.size();
        int neither = genomeSize - union.size();
        int onlyA = a.ids.size() - both;
        int onlyB = b.ids.size() - both;
        // The native table uses precisely the orientation supplied to R's fisher.test.
        int notA = genomeSize - a.ids.size();
        int notB = genomeSize - b.ids.size();
        double odds = FumaFisherExact.conditionalOddsRatio(
            new FumaFisherExact.Counts(neither, onlyA, onlyB, both));
        double p = HyperGeometric.cumulative(neither - 1.0, notA, a.ids.size(), notB, false, false);
        double jaccard = union.isEmpty() ? 0.0 : (double) both / union.size();
        return new Result(genomeSize, a.ids.size(), b.ids.size(),
            List.copyOf(intersection), List.copyOf(union), neither, onlyA, onlyB, both, jaccard, odds, p);
    }
}
