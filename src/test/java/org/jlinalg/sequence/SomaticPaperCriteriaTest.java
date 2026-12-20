/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.sequence.SomaticPaperCriteria.*;
import org.junit.jupiter.api.Test;

class SomaticPaperCriteriaTest {
    @Test void exactP042DoesNotRoundAcrossUpperBounds() {
        var slightlyHigh = new java.math.BigDecimal("0.05000000000000000000001");
        assertEquals(.05, slightlyHigh.doubleValue());
        var result = p042ExactMetrics(2L, 1L, java.math.BigDecimal.valueOf(15), slightlyHigh, null);
        assertEquals(Decision.FAIL, result.decision());
        assertEquals(Decision.UNASSESSABLE, result.criteria().get("panel_population_allele_frequency_at_most_0.01"));
        assertThrows(IllegalArgumentException.class, () -> p042ExactMetrics(2L, 1L, null, null,
                new java.math.BigDecimal("1.00000000000000000000001")));
    }
    @Test void p042KeepsAllReportedInclusiveBoundaries() {
        var a=p042Metrics(2L,1L,15.0,0.05,0.01);
        assertEquals(Decision.PASS,a.decision());assertEquals(5,a.criteria().size());
        assertTrue(a.criteria().values().stream().allMatch(x->x==Decision.PASS));
    }
    @Test void p042RetainsTheReportedUpperTumorFractionBound() {
        assertEquals(Decision.PASS,p042Metrics(2L,0L,60.0,Math.nextDown(.05),.001).decision());
        assertEquals(Decision.FAIL,p042Metrics(2L,0L,60.0,Math.nextUp(.05),.001).decision());
    }
    @Test void everyP042CriterionCanIndependentlyRefuse() {
        assertEquals(Decision.FAIL,p042Metrics(1L,1L,15.0,.05,.01).decision());
        assertEquals(Decision.FAIL,p042Metrics(2L,2L,15.0,.05,.01).decision());
        assertEquals(Decision.FAIL,p042Metrics(2L,1L,Math.nextDown(15.0),.05,.01).decision());
        assertEquals(Decision.FAIL,p042Metrics(2L,1L,15.0,.05,Math.nextUp(.01)).decision());
    }
    @Test void missingP042PopulationEvidenceStaysUnassessable() {
        var a=p042Metrics(2L,1L,15.0,.05,null);
        assertEquals(Decision.UNASSESSABLE,a.decision());
        assertEquals(Decision.UNASSESSABLE,a.criteria().get("panel_population_allele_frequency_at_most_0.01"));
        assertEquals(Decision.UNASSESSABLE,p042Metrics(null,null,null,null,null).decision());
    }
    @Test void knownRefusalAndUnknownEvidenceBothRemainVisible() {
        var a=p042Metrics(1L,1L,15.0,.05,null);
        assertEquals(Decision.FAIL,a.decision());assertTrue(a.criteria().containsValue(Decision.UNASSESSABLE));
    }
    @Test void p144StrictFractionsAndInclusiveReadBoundsAreDistinct() {
        assertEquals(Decision.FAIL,p144NucleotideSite(100,.05,Math.nextDown(.01),2L,2L,true).decision());
        assertEquals(Decision.FAIL,p144NucleotideSite(100,Math.nextUp(.05),.01,2L,2L,true).decision());
        assertEquals(Decision.PASS,p144NucleotideSite(100,Math.nextUp(.05),Math.nextDown(.01),2L,2L,true).decision());
        assertEquals(Decision.FAIL,p144NucleotideSite(100,.06,0.0,1L,2L,true).decision());
        assertEquals(Decision.FAIL,p144NucleotideSite(100,.06,0.0,2L,1L,true).decision());
    }
    @Test void p144PreservesBothInclusiveBlacklistIntervals() {
        for(long site:new long[]{513,514,524,525,3105,3107,3109})
            assertEquals(Decision.FAIL,p144NucleotideSite(site,.1,0.0,2L,2L,true).decision(),"site "+site);
        for(long site:new long[]{1,512,526,3104,3110})
            assertEquals(Decision.PASS,p144NucleotideSite(site,.1,0.0,2L,2L,true).decision(),"site "+site);
    }
    @Test void p144NeverInventsTheSeparateInHouseCallerIntersection() {
        var a=p144NucleotideSite(100,.1,0.0,2L,2L,null);
        assertEquals(Decision.UNASSESSABLE,a.decision());
        assertEquals(Decision.UNASSESSABLE,a.criteria().get("reported_in_house_caller_intersection"));
        assertEquals(Decision.FAIL,p144NucleotideSite(100,.1,0.0,2L,2L,false).decision());
    }
    @Test void p144MissingStrandEvidenceIsNotZeroOrPass() {
        var a=p144NucleotideSite(100,.1,0.0,null,2L,true);
        assertEquals(Decision.UNASSESSABLE,a.decision());
        assertEquals(Decision.UNASSESSABLE,a.criteria().get("tumor_alternate_forward_reads_at_least_2"));
    }
    @Test void depthFractionUsesItsDeclaredDenominatorAndPreservesUndefined() {
        assertTrue(alleleDepthFraction(0,0).isEmpty());
        assertEquals(0,alleleDepthFraction(15,0).orElseThrow());
        assertEquals(1,alleleDepthFraction(0,15).orElseThrow());
        assertEquals(.2,alleleDepthFraction(8,2).orElseThrow());
        assertEquals((double)Long.MAX_VALUE/Long.MAX_VALUE,alleleDepthFraction(0,Long.MAX_VALUE).orElseThrow());
    }
    @Test void invalidCountsCoordinatesAndIntegerOverflowAreRefused() {
        assertThrows(IllegalArgumentException.class,()->alleleDepthFraction(-1,0));
        assertThrows(ArithmeticException.class,()->alleleDepthFraction(Long.MAX_VALUE,1));
        assertThrows(IllegalArgumentException.class,()->p042Metrics(-1L,0L,15.0,.05,.01));
        assertThrows(IllegalArgumentException.class,()->p042Metrics(2L,-1L,15.0,.05,.01));
        assertThrows(IllegalArgumentException.class,()->p144NucleotideSite(0,.1,0.0,2L,2L,true));
        assertThrows(IllegalArgumentException.class,()->p144NucleotideSite(100,.1,0.0,-1L,2L,true));
    }
    @Test void nonfiniteAndOutOfDomainValuesAreRefusedWithoutRepair() {
        for(double value:new double[]{Double.NaN,Double.NEGATIVE_INFINITY,Double.POSITIVE_INFINITY,-.001,1.001}) {
            assertThrows(IllegalArgumentException.class,()->p042Metrics(2L,1L,15.0,value,.01));
            assertThrows(IllegalArgumentException.class,()->p042Metrics(2L,1L,15.0,.05,value));
            assertThrows(IllegalArgumentException.class,()->p144NucleotideSite(100,value,0.0,2L,2L,true));
            assertThrows(IllegalArgumentException.class,()->p144NucleotideSite(100,.1,value,2L,2L,true));
        }
        assertThrows(IllegalArgumentException.class,()->p042Metrics(2L,1L,Double.NaN,.05,.01));
        assertThrows(IllegalArgumentException.class,()->p042Metrics(2L,1L,256.0,.05,.01));
        assertThrows(IllegalArgumentException.class,()->p042Metrics(0L,1L,15.0,Double.NaN,.01));
    }
    @Test void assessmentsAreImmutableSnapshots() {
        var a=p042Metrics(2L,1L,15.0,.05,.01);
        assertThrows(UnsupportedOperationException.class,()->a.criteria().put("extra",Decision.PASS));
    }
}
