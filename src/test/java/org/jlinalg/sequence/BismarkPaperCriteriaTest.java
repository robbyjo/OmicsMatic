/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.sequence.BismarkPaperCriteria.*;
import static org.jlinalg.sequence.SomaticPaperCriteria.Decision.*;

class BismarkPaperCriteriaTest {
    @Test void p046CoverageIsInclusiveAndMissingIsNotZero() {
        assertEquals(FAIL,p046CoveredCytosine(9L).decision());assertEquals(PASS,p046CoveredCytosine(10L).decision());
        assertEquals(UNASSESSABLE,p046CoveredCytosine(null).decision());assertEquals(FAIL,p046CoveredCytosineCounts(0L,0L).decision());
        assertEquals(PASS,p046CoveredCytosineCounts(4L,6L).decision());assertEquals(UNASSESSABLE,p046CoveredCytosineCounts(10L,null).decision());
        assertThrows(ArithmeticException.class,()->p046CoveredCytosineCounts(Long.MAX_VALUE,1L));
    }
    @Test void p046ConversionIsStrictAndFractionUnitsAreExplicit() {
        assertEquals(FAIL,p046LambdaConversionEfficiency(0.99).decision());assertEquals(PASS,p046LambdaConversionEfficiency(Math.nextUp(0.99)).decision());
        assertEquals(UNASSESSABLE,p046LambdaConversionEfficiency(null).decision());assertThrows(IllegalArgumentException.class,()->p046LambdaConversionEfficiency(99.0));
    }
    @Test void exactLambdaCountsDoNotRoundLargeRatiosOrInventCoverage() {
        assertEquals(FAIL,p046LambdaCounts(1L,99L).decision());assertEquals(PASS,p046LambdaCounts(1L,100L).decision());
        assertEquals(UNASSESSABLE,p046LambdaCounts(0L,0L).decision());assertEquals(UNASSESSABLE,p046LambdaCounts(null,100L).decision());
        long factor=Long.MAX_VALUE/100;assertEquals(FAIL,p046LambdaCounts(factor,99*factor).decision());
        assertEquals(PASS,p046LambdaCounts(factor,99*factor+1).decision());
        assertEquals(FAIL,p046LambdaCounts(Long.MAX_VALUE,Long.MAX_VALUE).decision());
    }
    @Test void everyP061FractionBoundaryIsStrict() {
        assertEquals(PASS,p061PrimaryMethylome(Math.nextDown(0.05),Math.nextDown(0.2),Math.nextUp(0.5),500001L,Math.nextUp(0.5)).decision());
        assertEquals(FAIL,p061PrimaryMethylome(0.05,0.1,0.8,1000000L,0.8).decision());
        assertEquals(FAIL,p061PrimaryMethylome(0.01,0.2,0.8,1000000L,0.8).decision());
        assertEquals(FAIL,p061PrimaryMethylome(0.01,0.1,0.5,1000000L,0.8).decision());
        assertEquals(FAIL,p061PrimaryMethylome(0.01,0.1,0.8,1000000L,0.5).decision());
    }
    @Test void p061ReadBoundsAreStrictAndMissingEvidenceStaysVisible() {
        for(long n:new long[]{500000,10000000})assertEquals(FAIL,p061PrimaryMethylome(0.01,0.1,0.8,n,0.8).decision());
        for(long n:new long[]{500001,9999999})assertEquals(PASS,p061PrimaryMethylome(0.01,0.1,0.8,n,0.8).decision());
        var absent=p061PrimaryMethylome(null,null,null,null,null);assertEquals(UNASSESSABLE,absent.decision());assertEquals(6,absent.criteria().size());
        assertEquals(UNASSESSABLE,p061PrimaryMethylome(null,0.1,0.8,1000000L,0.8).decision());
        assertEquals(FAIL,p061PrimaryMethylome(null,0.2,null,null,null).decision());
        assertThrows(UnsupportedOperationException.class,()->absent.criteria().put("invented",PASS));
    }
    @Test void cisContactDistanceAndCountHaveDistinctStrictBounds() {
        assertEquals(FAIL,p061CisLongRangeContact(true,1L,2501L).decision());assertEquals(PASS,p061CisLongRangeContact(true,1L,2502L).decision());
        assertEquals(PASS,p061CisLongRangeContact(true,Long.MAX_VALUE,0L).decision());assertEquals(FAIL,p061CisLongRangeContact(false,1L,10000L).decision());
        assertEquals(UNASSESSABLE,p061CisLongRangeContact(null,1L,10000L).decision());assertEquals(UNASSESSABLE,p061CisLongRangeContact(true,null,10000L).decision());
        assertEquals(FAIL,p061Snm3cContactCount(50000L).decision());assertEquals(PASS,p061Snm3cContactCount(50001L).decision());assertEquals(UNASSESSABLE,p061Snm3cContactCount(null).decision());
    }
    @Test void reportedLambdaObservationIsSeparateFromCellEligibility() {
        assertEquals(FAIL,p061ReportedLambdaObservation(0.01).decision());assertEquals(PASS,p061ReportedLambdaObservation(Math.nextDown(0.01)).decision());
        assertEquals(UNASSESSABLE,p061ReportedLambdaObservation(null).decision());
        assertEquals(PASS,p061PrimaryMethylome(0.01,0.1,0.8,1000000L,0.8).decision());
    }
    @Test void invalidNumericalEvidenceIsNeverRepairedOrHiddenByOtherFailure() {
        for(double bad:new double[]{Double.NaN,Double.POSITIVE_INFINITY,Double.NEGATIVE_INFINITY,-0.1,1.1}) {
            assertThrows(IllegalArgumentException.class,()->p046LambdaConversionEfficiency(bad));
            assertThrows(IllegalArgumentException.class,()->p061PrimaryMethylome(bad,0.2,null,0L,null));
            assertThrows(IllegalArgumentException.class,()->p061PrimaryMethylome(null,bad,null,null,null));
            assertThrows(IllegalArgumentException.class,()->p061PrimaryMethylome(null,null,bad,null,null));
            assertThrows(IllegalArgumentException.class,()->p061PrimaryMethylome(null,null,null,null,bad));
            assertThrows(IllegalArgumentException.class,()->p061ReportedLambdaObservation(bad));
        }
        assertThrows(IllegalArgumentException.class,()->p046CoveredCytosine(-1L));assertThrows(IllegalArgumentException.class,()->p046LambdaCounts(-1L,null));
        assertThrows(IllegalArgumentException.class,()->p061PrimaryMethylome(null,null,null,-1L,null));
        assertThrows(IllegalArgumentException.class,()->p061CisLongRangeContact(false,-1L,4L));assertThrows(IllegalArgumentException.class,()->p061Snm3cContactCount(-1L));
    }
}
