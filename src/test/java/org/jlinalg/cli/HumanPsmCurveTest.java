/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.TreeSet;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class HumanPsmCurveTest {
    private static void add(HumanPsmCurve curve, double score, int targets, int decoys) {
        for (int i=0; i<targets; ++i) curve.add(score,false);
        for (int i=0; i<decoys; ++i) curve.add(score,true);
    }

    @Test void descendingTiesAndSuffixMinimumIncludeLeadingDecoys() {
        var curve = new HumanPsmCurve(true,false);
        add(curve,90,1,1);
        add(curve,100,0,1);
        add(curve,50,0,5);
        add(curve,70,0,1);
        add(curve,60,1,0);
        add(curve,80,2,0);
        add(curve,90,1,0);
        var actual = curve.finish();
        assertEquals(List.of(100d,90d,80d,70d,60d,50d),new ArrayList<>(actual.keySet()));
        assertEquals(new HumanPsmCurve.Tier(0,1,0,1,Double.POSITIVE_INFINITY,0.5),actual.get(100d));
        assertEquals(new HumanPsmCurve.Tier(2,1,2,2,1,0.5),actual.get(90d));
        assertEquals(new HumanPsmCurve.Tier(2,0,4,2,0.5,0.5),actual.get(80d));
        assertEquals(new HumanPsmCurve.Tier(0,1,4,3,0.75,0.6),actual.get(70d));
        assertEquals(new HumanPsmCurve.Tier(1,0,5,3,0.6,0.6),actual.get(60d));
        assertEquals(new HumanPsmCurve.Tier(0,5,5,8,1.6,1.6),actual.get(50d));
    }

    @Test void ascendingPlusOneIsAppliedOncePerCumulativeRatio() {
        var curve = new HumanPsmCurve(false,true);
        add(curve,0.05,3,0);
        add(curve,0.20,0,1);
        add(curve,0.01,1,0);
        add(curve,0.02,1,1);
        var actual = curve.finish();
        assertEquals(List.of(0.01,0.02,0.05,0.20),new ArrayList<>(actual.keySet()));
        assertEquals(new HumanPsmCurve.Tier(1,0,1,0,1,0.4),actual.get(0.01));
        assertEquals(new HumanPsmCurve.Tier(1,1,2,1,1,0.4),actual.get(0.02));
        assertEquals(new HumanPsmCurve.Tier(3,0,5,1,0.4,0.4),actual.get(0.05));
        assertEquals(new HumanPsmCurve.Tier(0,1,5,2,0.6,0.6),actual.get(0.20));
    }

    @Test void anEntirelyTiedPopulationHasOneUncappedTier() {
        var curve = new HumanPsmCurve(true,true);
        add(curve,0.75,1,2);
        var tiers = curve.finish();
        assertEquals(1,tiers.size());
        assertEquals(new HumanPsmCurve.Tier(1,2,1,2,3,3),tiers.get(0.75));
    }

    @Test void signedZeroCoalescesWithoutRoundingOtherScores() {
        var curve = new HumanPsmCurve(false,false);
        curve.add(-0.0,true);
        curve.add(+0.0,false);
        curve.add(Double.MIN_VALUE,false);
        curve.add(1.0,true);
        curve.add(Math.nextUp(1.0),false);
        curve.add(Double.MAX_VALUE,false);
        var tiers = curve.finish();
        assertEquals(5,tiers.size());
        assertEquals(0L,Double.doubleToLongBits(tiers.firstKey()));
        assertEquals(new HumanPsmCurve.Tier(1,1,1,1,1,0.5),tiers.get(+0.0));
        assertSame(tiers.get(+0.0),tiers.get(-0.0));
        assertEquals(2,tiers.get(Double.MIN_VALUE).cumulativeTargets());
    }

    @ParameterizedTest @ValueSource(booleans={false,true})
    void oneClassProducesDescriptiveRatiosOnly(boolean plusOne) {
        var targets = new HumanPsmCurve(false,plusOne);
        var decoys = new HumanPsmCurve(true,plusOne);
        for (int i=1;i<=2;i++) {
            targets.add(i,false);
            decoys.add(i,true);
        }
        for (var t : targets.finish().values()) {
            assertEquals(plusOne ? 1.0/t.cumulativeTargets() : 0.0,t.fdr());
            assertTrue(Double.isNaN(t.q()));
        }
        for (var t : decoys.finish().values()) {
            assertEquals(Double.POSITIVE_INFINITY,t.fdr());
            assertTrue(Double.isNaN(t.q()));
        }
    }

    @Test void emptyAndNonemptySnapshotsAreImmutableAndIndependent() {
        var curve = new HumanPsmCurve(false,false);
        var empty = curve.finish();
        curve.add(0,false);
        curve.add(1,true);
        var first = curve.finish();
        assertEquals(0.0,first.firstEntry().getValue().q());
        assertEquals(first,curve.finish());
        assertThrows(UnsupportedOperationException.class,first::pollFirstEntry);
        assertThrows(UnsupportedOperationException.class,() -> first.descendingMap().clear());
        assertThrows(UnsupportedOperationException.class,() -> first.entrySet().iterator().next()
                .setValue(first.lastEntry().getValue()));
        curve.add(1,false);
        assertTrue(empty.isEmpty());
        assertEquals(1,first.lastEntry().getValue().cumulativeTargets());
        assertEquals(2,curve.finish().lastEntry().getValue().cumulativeTargets());
    }

    @ParameterizedTest
    @ValueSource(doubles={-1.0,-Double.MIN_VALUE,Double.POSITIVE_INFINITY,Double.NEGATIVE_INFINITY,Double.NaN})
    void invalidScoreLeavesBothClassesUntouched(double score) {
        var curve = new HumanPsmCurve(true,false);
        assertThrows(IllegalArgumentException.class,() -> curve.add(score,false));
        assertThrows(IllegalArgumentException.class,() -> curve.add(score,true));
        assertTrue(curve.finish().isEmpty());
        add(curve,1,1,1);
        assertEquals(new HumanPsmCurve.Tier(1,1,1,1,1.0,1.0),curve.finish().get(1.0));
    }

    @Test void randomizedCurvesMatchDirectCountingAtEveryThreshold() {
        var rng = new Random(3092026L);
        for (boolean descending : new boolean[]{false,true}) {
            for (boolean corrected : new boolean[]{false,true}) {
                for (int trial=0;trial<80;trial++) {
                    var curve = new HumanPsmCurve(descending,corrected);
                    var targets = new ArrayList<Double>();
                    var decoys = new ArrayList<Double>();
                    var scores = new TreeSet<Double>();
                    int n = rng.nextInt(70);
                    for (int i=0;i<n;i++) {
                        double score = rng.nextInt(13)/10.0;
                        boolean decoy = rng.nextInt(4)==0;
                        curve.add(score,decoy);
                        scores.add(score);
                        (decoy ? decoys : targets).add(score);
                    }
                    var tiers = curve.finish();
                    var ordered = new ArrayList<>(scores);
                    if (descending) Collections.reverse(ordered);
                    assertEquals(ordered,new ArrayList<>(tiers.keySet()));
                    for (double cutoff : scores) {
                        var tier = tiers.get(cutoff);
                        assertEquals(Collections.frequency(targets,cutoff),tier.targets());
                        assertEquals(Collections.frequency(decoys,cutoff),tier.decoys());
                        double q = Double.POSITIVE_INFINITY;
                        // Try every threshold admitting this score, independently recounting the input.
                        for (double threshold : scores) {
                            if (descending ? threshold>cutoff : threshold<cutoff) continue;
                            long t = retained(targets,threshold,descending);
                            long d = retained(decoys,threshold,descending);
                            double fdr = t==0 ? Double.POSITIVE_INFINITY : (double)(d+(corrected ? 1 : 0))/t;
                            if (threshold==cutoff) {
                                assertEquals(t,tier.cumulativeTargets());
                                assertEquals(d,tier.cumulativeDecoys());
                                assertEquals(fdr,tier.fdr());
                            }
                            q = Math.min(q,fdr);
                        }
                        if (targets.isEmpty() || decoys.isEmpty()) assertTrue(Double.isNaN(tier.q()));
                        else assertEquals(q,tier.q());
                    }
                }
            }
        }
    }

    private static long retained(List<Double> scores,double threshold,boolean descending) {
        long count = 0;
        for (double score : scores) if (descending ? score>=threshold : score<=threshold) ++count;
        return count;
    }
}
