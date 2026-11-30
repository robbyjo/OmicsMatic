/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.math.BigInteger;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.BooleanSupplier;
import static org.jlinalg.sequence.SomaticPaperCriteria.Decision;
import static org.jlinalg.sequence.SomaticPaperCriteria.Assessment;

/** Source-reported supplied-evidence masks. No caller, VAF estimator, binomial
 * convention, annotation resource or association model is inferred or refitted.
 * Missing evidence stays unassessable; every criterion remains visible.
 */
public final class Strelka2PaperCriteria {
    private Strelka2PaperCriteria() { }

    /** P132, DOI10.1038/s41588-023-01555-z, CPLD-CH paragraph42.
     * Depth>10 and inclusive VAF[0.01,0.99]. The source does not identify the
     * depth field/estimator; supply the actual evidence explicitly. FILTER=PASS
     * is a separate supplied criterion, not a reconstructed caller score.
     */
    public static Assessment p132CpldCall(Long reportedDepth,Boolean originalFilterPass,
            Double reportedAlleleFraction) {
        count(reportedDepth);fraction(reportedAlleleFraction);
        var c=new LinkedHashMap<String,Decision>();
        c.put("reported_depth_strictly_above_10",check(reportedDepth,()->reportedDepth>10));
        c.put("original_FILTER_is_PASS",check(originalFilterPass,()->originalFilterPass));
        c.put("reported_VAF_at_least_0.01",check(reportedAlleleFraction,()->reportedAlleleFraction>=0.01));
        c.put("reported_VAF_at_most_0.99",check(reportedAlleleFraction,()->reportedAlleleFraction<=0.99));
        return assessment(c);
    }

    /** A supplied binomial P>0.05 marks a potential germline call in paragraph42.
     * PASS here means "potential germline", not a passed somatic call.
     * The paper does not establish the exact binomial tail convention/counts.
     */
    public static Assessment p132PotentialGermline(Double suppliedBinomialP) {
        fraction(suppliedBinomialP);
        return assessment(Map.of("supplied_binomial_P_strictly_above_0.05",check(suppliedBinomialP,()->suppliedBinomialP>0.05)));
    }

    /** Cohort eligibility: remove only when observations>5 AND potential-germline
     * proportion>75%. Exact integer comparison retains equality and avoids
     * floating-point rounding/overflow. Observations must cover the complete
     * declared cohort, not a prefix, and the same allele/identity convention.
     */
    public static Assessment p132CpldCohort(Long observations,Long potentialGermlineCalls) {
        count(observations);count(potentialGermlineCalls);
        if(observations!=null&&potentialGermlineCalls!=null&&potentialGermlineCalls>observations)
            throw new IllegalArgumentException("Potential germline calls exceed complete observations");
        Decision value;
        if(observations==null)value=Decision.UNASSESSABLE;
        else if(observations<=5)value=Decision.PASS;
        else if(potentialGermlineCalls==null)value=Decision.UNASSESSABLE;
        else value=BigInteger.valueOf(potentialGermlineCalls).multiply(BigInteger.valueOf(4))
                .compareTo(BigInteger.valueOf(observations).multiply(BigInteger.valueOf(3)))>0?Decision.FAIL:Decision.PASS;
        return assessment(Map.of("not_both_observations_above5_and_potential_germline_above75percent",value));
    }

    /** Distinct CHIP definition, paragraph44. Resource/candidate membership and
     * the ambiguous jointly stated age/rs7705526 association rule must be
     * established externally and supplied explicitly. No candidate list,
     * association interpretation or TET2 protein-to-genome mapping is invented.
     * reportedTet2Exception denotes an independently established exact source
     * exception (H1904R/I1873T/T1884A), not general TET2 membership.
     */
    public static Assessment p132ChipCall(Long reportedDepth,Long reportedMinimumAlternateDepth,
            Boolean inReportedCandidateGenesExcludingU2af1,Boolean inReportedVlasschaertTable,
            Long completeCohortOccurrences,Boolean suppliedAgeAndRsAssociationRulePassed,
            Double suppliedBinomialP,Boolean reportedTet2Exception) {
        count(reportedDepth);count(reportedMinimumAlternateDepth);count(completeCohortOccurrences);fraction(suppliedBinomialP);
        var c=new LinkedHashMap<String,Decision>();
        c.put("reported_depth_at_least20",check(reportedDepth,()->reportedDepth>=20));
        c.put("reported_minAD_at_least3",check(reportedMinimumAlternateDepth,()->reportedMinimumAlternateDepth>=3));
        c.put("reported_candidate_genes_excluding_U2AF1",check(inReportedCandidateGenesExcludingU2af1,()->inReportedCandidateGenesExcludingU2af1));
        c.put("reported_Vlasschaert_table_membership",check(inReportedVlasschaertTable,()->inReportedVlasschaertTable));
        c.put("association_rule_if_at_least15_occurrences",completeCohortOccurrences==null?Decision.UNASSESSABLE:
                completeCohortOccurrences<15?Decision.PASS:check(suppliedAgeAndRsAssociationRulePassed,()->suppliedAgeAndRsAssociationRulePassed));
        Decision germline;
        if(Boolean.TRUE.equals(reportedTet2Exception)||suppliedBinomialP!=null&&suppliedBinomialP<=0.01)germline=Decision.PASS;
        else if(suppliedBinomialP!=null&&Boolean.FALSE.equals(reportedTet2Exception))germline=Decision.FAIL;
        else germline=Decision.UNASSESSABLE;
        c.put("supplied_binomial_P_at_most0.01_or_exact_reported_TET2_exception",germline);
        return assessment(c);
    }

    private static Decision check(Object evidence,BooleanSupplier predicate) {
        return evidence==null?Decision.UNASSESSABLE:predicate.getAsBoolean()?Decision.PASS:Decision.FAIL;
    }
    private static Assessment assessment(Map<String,Decision> criteria) {
        Decision result=criteria.containsValue(Decision.FAIL)?Decision.FAIL:
                criteria.containsValue(Decision.UNASSESSABLE)?Decision.UNASSESSABLE:Decision.PASS;
        return new Assessment(result,criteria);
    }
    private static void count(Long value) {if(value!=null&&value<0)throw new IllegalArgumentException("Negative supplied evidence count");}
    private static void fraction(Double value) {if(value!=null&&(!Double.isFinite(value)||value<0||value>1))throw new IllegalArgumentException("Invalid/nonfinite supplied probability or allele fraction");}
}
