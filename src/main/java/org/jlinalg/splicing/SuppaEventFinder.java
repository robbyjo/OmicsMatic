/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.splicing;

import java.util.*;

import static org.jlinalg.splicing.SuppaEventAnnotation.*;

/** Per-gene SUPPA2 alternative transcript memberships in genomic coordinate order. */
final class SuppaEventFinder {
    enum Kind { SE, MX, RI, RIGHT_SITE, LEFT_SITE, FIRST, LAST }
    static final class Event {
        final List<Integer> coords;
        List<String> positive = new ArrayList<>(), negative = new ArrayList<>();
        Event(List<Integer> coords) { this.coords = coords; }
    }
    record Pattern(List<Integer> coords, List<String> members) {}
    private static List<Integer> c(Integer... values) { return List.of(values); }
    private final LinkedHashMap<List<Integer>, List<String>> junctions = new LinkedHashMap<>(),
            triples = new LinkedHashMap<>(), leftEnds = new LinkedHashMap<>(), rightEnds = new LinkedHashMap<>(),
            first = new LinkedHashMap<>(), last = new LinkedHashMap<>(), introns = new LinkedHashMap<>();
    private final Map<String, List<Exon>> transcripts = new LinkedHashMap<>();
    private final boolean variable;

    SuppaEventFinder(Gene gene, boolean variable) {
        this.variable = variable;
        for (Transcript tx : gene.ordered()) {
            var exons = List.copyOf(tx.exons);
            transcripts.put(tx.id, exons);
            for (int i = 0; i + 1 < exons.size(); i++) {
                Exon a = exons.get(i), b = exons.get(i + 1);
                add(junctions, c(a.end(), b.start()), tx.id);
                add(leftEnds, c(a.end()), tx.id);
                add(rightEnds, c(b.start()), tx.id);
                add(introns, c(a.start(), a.end(), b.start(), b.end()), tx.id);
                if (i == 0) add(first, c(a.start(), a.end(), b.start()), tx.id);
                if (i + 2 == exons.size()) add(last, c(a.end(), b.start(), b.end()), tx.id);
                if (i + 2 < exons.size()) add(triples, c(a.end(), b.start(), b.end(), exons.get(i+2).start()), tx.id);
            }
        }
    }
    private static void add(Map<List<Integer>, List<String>> patterns, List<Integer> key, String tx) {
        patterns.computeIfAbsent(key, ignored -> new ArrayList<>()).add(tx);
    }
    private static Event event(Map<List<Integer>, Event> events, List<Integer> coords) {
        return events.computeIfAbsent(coords, Event::new);
    }
    private static List<Integer> joined(List<Integer> a, List<Integer> b) {
        var result = new ArrayList<>(a); result.addAll(b); return result;
    }
    private static long anchor(List<Integer> p, int index) {
        return index == -1 ? (long)p.get(0) + p.get(3) : p.get(index);
    }
    private static Map<Long, List<Pattern>> index(Map<List<Integer>,List<String>> patterns, int key) {
        var byAnchor = new HashMap<Long,List<Pattern>>();
        patterns.forEach((coords,tx) -> byAnchor.computeIfAbsent(anchor(coords,key), k -> new ArrayList<>())
                .add(new Pattern(coords,tx)));
        return byAnchor;
    }

    Collection<Event> find(Kind kind, int threshold) {
        Map<List<Integer>,Event> found = new LinkedHashMap<>();
        switch (kind) {
            case SE -> triples.forEach((p, tx) -> {
                var alt = junctions.get(c(p.get(0),p.get(3)));
                if (alt != null) { var e = event(found,p); e.positive.addAll(tx); e.negative.addAll(alt); }
            });
            case MX -> {
                var candidates = index(triples, -1);
                triples.forEach((p, tx) -> {
                    // The released comparison matches the *sum* of the two flank coordinates.
                    for (Pattern prior : candidates.get(anchor(p,-1))) {
                        if (prior.coords.get(2) < p.get(1)) {
                            var e = event(found,joined(prior.coords,p));
                            e.positive = prior.members;
                            e.negative.addAll(tx);
                        }
                    }
                });
            }
            case FIRST, LAST -> {
                boolean left = kind == Kind.FIRST;
                var patterns = left ? first : last;
                int key = left ? 2 : 0;
                var candidates = index(patterns,key);
                patterns.forEach((p, tx) -> {
                    for (Pattern other : candidates.get(anchor(p,key))) {
                        if (p.get(left ? 1 : 2) < other.coords.get(left ? 0 : 1)) {
                            var e = event(found,joined(p,other.coords));
                            e.positive.addAll(tx);
                            e.negative = other.members;
                        }
                    }
                });
            }
            case RI -> retained(found);
            case RIGHT_SITE, LEFT_SITE -> sites(found,kind == Kind.RIGHT_SITE);
        }
        if (variable && threshold > 0) {
            // The original constructs each class independently. Share its lists only within this class.
            var local = new IdentityHashMap<List<String>,List<String>>();
            for (Event e : found.values()) {
                e.positive = local.computeIfAbsent(e.positive, ArrayList::new);
                e.negative = local.computeIfAbsent(e.negative, ArrayList::new);
            }
            merge(found.values(),kind,threshold);
        }
        return found.values();
    }

    private void retained(Map<List<Integer>,Event> found) {
        var bySpan = new HashMap<List<Integer>,List<Pattern>>();
        if (!variable) introns.forEach((p,tx) -> bySpan.computeIfAbsent(c(p.get(0),p.get(3)), k -> new ArrayList<>())
                .add(new Pattern(p,tx)));
        transcripts.forEach((tx,exons) -> {
            for (Exon exon : exons) {
                if (variable) {
                    junctions.forEach((p,alt) -> {
                        if (exon.start() < p.get(0) && exon.end() > p.get(1)) {
                            var e = event(found,p); e.positive.add(tx); e.negative = alt;
                        }
                    });
                } else {
                    for (Pattern p : bySpan.getOrDefault(c(exon.start(),exon.end()), List.of())) {
                        var e = event(found,p.coords); e.positive.add(tx); e.negative = p.members;
                    }
                }
            }
        });
    }

    private void sites(Map<List<Integer>,Event> found, boolean right) {
        int shared = right ? 1 : 0;
        var byAnchor = variable ? Map.<Long,List<Pattern>>of() : index(junctions,shared);
        var ends = right ? leftEnds : rightEnds;
        transcripts.forEach((tx,exons) -> {
            for (int i = 0; i + 1 < exons.size(); i++) {
                Exon a = exons.get(i), b = exons.get(i+1);
                Exon longer = right ? a : b;
                if (variable) {
                    ends.forEach((p,txs) -> {
                        int shorter = p.get(0);
                        if (longer.start() < shorter && shorter < longer.end()) {
                            var e = event(found,c(right ? longer.end() : longer.start(), shorter));
                            e.positive.add(tx); e.negative = txs;
                        }
                    });
                } else {
                    var j = c(a.end(),b.start());
                    for (Pattern other : byAnchor.get((long)j.get(shared))) {
                        int shorter = other.coords.get(right ? 0 : 1);
                        if (longer.start() < shorter && shorter < longer.end()) {
                            var e = event(found,joined(j,other.coords)); e.positive.add(tx); e.negative = other.members;
                        }
                    }
                }
            }
        });
    }

    private static List<Integer> fixed(Kind kind, List<Integer> c) {
        return switch (kind) {
            case RI -> List.of();
            case RIGHT_SITE, LEFT_SITE -> List.of(c.get(0));
            case SE -> List.of(c.get(1),c.get(2));
            case MX -> List.of(c.get(1),c.get(2),c.get(5),c.get(6));
            case FIRST, LAST -> List.of(c.get(1),c.get(4));
        };
    }
    private static void merge(Collection<Event> events, Kind kind, int threshold) {
        int[] moving = switch (kind) {
            case RI -> new int[]{0,1};
            case RIGHT_SITE, LEFT_SITE -> new int[]{1};
            case SE, MX -> new int[]{0,3};
            case FIRST -> new int[]{0,2,3};
            case LAST -> new int[]{0,2,5};
        };
        var groups = new HashMap<List<Integer>,List<Event>>();
        for (Event e : events) groups.computeIfAbsent(fixed(kind,e.coords), ignored -> new ArrayList<>()).add(e);
        // Update in the original encounter order. Earlier neighbors can already carry extra transcripts.
        var neighbors = new IdentityHashMap<Event,List<Event>>();
        for (var group : groups.values()) {
            for (int i=0; i<group.size(); i++) {
                Event a=group.get(i);
                for (int j=i+1; j<group.size(); j++) {
                    Event b=group.get(j);
                    boolean close=true;
                    for (int n:moving) if (Math.abs((long)a.coords.get(n)-b.coords.get(n))>threshold) {close=false;break;}
                    if (close) {
                        neighbors.computeIfAbsent(a,unused->new ArrayList<>()).add(b);
                        neighbors.computeIfAbsent(b,unused->new ArrayList<>()).add(a);
                    }
                }
            }
        }
        for (Event a:events) for (Event b:neighbors.getOrDefault(a,List.of())) {
            appendNew(a.positive,b.positive);
            appendNew(a.negative,b.negative);
        }
    }
    private static void appendNew(List<String> target,List<String> source) {
        if (target != source) {
            var seen = new HashSet<>(target);
            for (String tx : source) if (!seen.contains(tx)) target.add(tx);
        }
    }
}
