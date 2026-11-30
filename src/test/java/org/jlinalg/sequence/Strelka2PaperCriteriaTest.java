/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;
import org.junit.jupiter.api.Test;
import java.math.BigInteger;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.sequence.Strelka2PaperCriteria.*;
import static org.jlinalg.sequence.SomaticPaperCriteria.Decision.*;

class Strelka2PaperCriteriaTest {
    @Test void cpldDepthIsStrict() {
        assertEquals(FAIL,p132CpldCall(10L,true,0.5).decision());
        assertEquals(PASS,p132CpldCall(11L,true,0.5).decision());
    }
    @Test void cpldVafBoundsAreInclusive() {
        for(double v:new double[]{0.01,0.99})assertEquals(PASS,p132CpldCall(11L,true,v).decision());
        for(double v:new double[]{Math.nextDown(0.01),Math.nextUp(0.99)})assertEquals(FAIL,p132CpldCall(11L,true,v).decision());
    }
    @Test void originalFilterAndMissingFieldsStaySeparate() {
        var result=p132CpldCall(null,false,null);assertEquals(FAIL,result.decision());
        assertEquals(UNASSESSABLE,result.criteria().get("reported_depth_strictly_above_10"));
        assertEquals(UNASSESSABLE,p132CpldCall(11L,true,null).decision());
        assertThrows(UnsupportedOperationException.class,()->result.criteria().put("invented",PASS));
    }
    @Test void potentialGermlineUsesStrictSuppliedP() {
        assertEquals(FAIL,p132PotentialGermline(0.05).decision());
        assertEquals(PASS,p132PotentialGermline(Math.nextUp(0.05)).decision());
        assertEquals(UNASSESSABLE,p132PotentialGermline(null).decision());
    }
    @Test void cohortNeedsBothStrictConditions() {
        assertEquals(PASS,p132CpldCohort(5L,5L).decision());
        assertEquals(FAIL,p132CpldCohort(6L,5L).decision());
        assertEquals(PASS,p132CpldCohort(8L,6L).decision());
        assertEquals(FAIL,p132CpldCohort(8L,7L).decision());
    }
    @Test void cohortComparisonDoesNotRoundLargeIntegersOrOverflow() {
        long n=Long.MAX_VALUE,k=BigInteger.valueOf(n).multiply(BigInteger.valueOf(3)).divide(BigInteger.valueOf(4)).longValueExact();
        assertEquals(PASS,p132CpldCohort(n,k).decision());
        assertEquals(FAIL,p132CpldCohort(n,k+1).decision());
    }
    @Test void absentCohortEvidenceIsNotInvented() {
        assertEquals(UNASSESSABLE,p132CpldCohort(null,3L).decision());
        assertEquals(UNASSESSABLE,p132CpldCohort(6L,null).decision());
        assertEquals(PASS,p132CpldCohort(5L,null).decision());
        assertThrows(IllegalArgumentException.class,()->p132CpldCohort(2L,3L));
    }
    @Test void chipHasSeparateInclusiveDepthAndAlternateDepth() {
        assertEquals(PASS,p132ChipCall(20L,3L,true,true,14L,null,0.01,false).decision());
        assertEquals(FAIL,p132ChipCall(19L,3L,true,true,14L,null,0.01,false).decision());
        assertEquals(FAIL,p132ChipCall(20L,2L,true,true,14L,null,0.01,false).decision());
    }
    @Test void associationRuleBecomesApplicableAtFifteen() {
        assertEquals(PASS,p132ChipCall(20L,3L,true,true,14L,null,0.01,false).decision());
        assertEquals(UNASSESSABLE,p132ChipCall(20L,3L,true,true,15L,null,0.01,false).decision());
        assertEquals(PASS,p132ChipCall(20L,3L,true,true,15L,true,0.01,false).decision());
        assertEquals(FAIL,p132ChipCall(20L,3L,true,true,15L,false,0.01,false).decision());
    }
    @Test void chipGermlineRuleAndExactExceptionsStayExplicit() {
        assertEquals(PASS,p132ChipCall(20L,3L,true,true,14L,null,0.01,false).decision());
        assertEquals(FAIL,p132ChipCall(20L,3L,true,true,14L,null,Math.nextUp(0.01),false).decision());
        assertEquals(PASS,p132ChipCall(20L,3L,true,true,14L,null,0.8,true).decision());
        assertEquals(UNASSESSABLE,p132ChipCall(20L,3L,true,true,14L,null,0.8,null).decision());
        assertEquals(PASS,p132ChipCall(20L,3L,true,true,14L,null,null,true).decision());
    }
    @Test void candidateAndVariantListMembershipAreIndependentRequiredEvidence() {
        assertEquals(FAIL,p132ChipCall(20L,3L,false,true,14L,null,0.01,false).decision());
        assertEquals(FAIL,p132ChipCall(20L,3L,true,false,14L,null,0.01,false).decision());
        assertEquals(UNASSESSABLE,p132ChipCall(20L,3L,null,true,14L,null,0.01,false).decision());
    }
    @Test void missingChipEvidenceRemainsVisible() {
        var result=p132ChipCall(null,null,null,null,null,null,null,null);
        assertEquals(UNASSESSABLE,result.decision());assertEquals(6,result.criteria().size());
        assertTrue(result.criteria().values().stream().allMatch(x->x==UNASSESSABLE));
    }
    @Test void invalidProbabilitiesAndVafRefuseRepair() {
        for(double v:new double[]{Double.NaN,Double.NEGATIVE_INFINITY,Double.POSITIVE_INFINITY,-0.01,1.01}) {
            assertThrows(IllegalArgumentException.class,()->p132CpldCall(20L,true,v));
            assertThrows(IllegalArgumentException.class,()->p132PotentialGermline(v));
            assertThrows(IllegalArgumentException.class,()->p132ChipCall(20L,3L,true,true,14L,null,v,true));
        }
    }
    @Test void negativeCountsAndInconsistentCohortsAreInvalid() {
        assertThrows(IllegalArgumentException.class,()->p132CpldCall(-1L,true,0.2));
        assertThrows(IllegalArgumentException.class,()->p132CpldCohort(-1L,0L));
        assertThrows(IllegalArgumentException.class,()->p132CpldCohort(0L,-1L));
        assertThrows(IllegalArgumentException.class,()->p132ChipCall(20L,-1L,true,true,14L,null,0.01,false));
        assertThrows(IllegalArgumentException.class,()->p132ChipCall(20L,3L,true,true,-1L,null,0.01,false));
    }
}
