/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.math.BigInteger;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.BooleanSupplier;
import static org.jlinalg.sequence.SomaticPaperCriteria.Assessment;
import static org.jlinalg.sequence.SomaticPaperCriteria.Decision;

/** Literal supplied-evidence criteria from the Bismark paper-use census.
 * This class does not infer weighted methylation estimators, sample membership,
 * cell/read identity, mapping denominators, contact deduplication or reference
 * resources. Null evidence stays unassessable; nonfinite values are invalid.
 * These criteria do not reproduce the caller, YAP pipeline or clustering QC.
 */
public final class BismarkPaperCriteria {
    private BismarkPaperCriteria() { }

    /** P046, DOI10.1038/s41586-026-10987-6, paragraph34: downstream
     * cytosines require coverage at least10 after the reported processing.
     * Supply the source's actual coverage definition; no read count is invented.
     */
    public static Assessment p046CoveredCytosine(Long suppliedCoverage) {
        count(suppliedCoverage);
        return assessment(Map.of("supplied_C_coverage_at_least10",check(suppliedCoverage,()->suppliedCoverage>=10)));
    }

    /** Explicit count-based coverage, only when the supplied fields are the
     * methylated/unmethylated coverage counts for the same source cytosine.
     * Overflow is an error; missing fields do not become zero.
     */
    public static Assessment p046CoveredCytosineCounts(Long methylated,Long unmethylated) {
        count(methylated);count(unmethylated);
        return p046CoveredCytosine(methylated==null||unmethylated==null?null:Math.addExact(methylated,unmethylated));
    }

    /** P046 paragraph34: reported lambda conversion efficiency strictly>99%.
     * Supply a fraction in[0,1], not a percentage in[0,100]. This does not
     * infer which lambda bases, alignments or contexts the authors counted.
     */
    public static Assessment p046LambdaConversionEfficiency(Double suppliedEfficiency) {
        fraction(suppliedEfficiency);
        return assessment(Map.of("supplied_lambda_conversion_efficiency_strictly_above0.99",
                check(suppliedEfficiency,()->suppliedEfficiency>0.99)));
    }

    /** Count-based alternative ONLY when unmethylated/(methylated+unmethylated)
     * is the explicitly supplied conversion estimator. Exact arithmetic avoids
     * rounding a very large count ratio to the99% boundary. Zero total coverage
     * is unassessable, not perfect conversion or biological absence.
     */
    public static Assessment p046LambdaCounts(Long methylated,Long unmethylated) {
        count(methylated);count(unmethylated);Decision value=Decision.UNASSESSABLE;
        if(methylated!=null&&unmethylated!=null) {
            var m=BigInteger.valueOf(methylated);var u=BigInteger.valueOf(unmethylated);var total=m.add(u);
            if(total.signum()>0)value=u.multiply(BigInteger.valueOf(100)).compareTo(total.multiply(BigInteger.valueOf(99)))>0?Decision.PASS:Decision.FAIL;
        }
        return assessment(Map.of("explicit_unmethylated_over_total_strictly_above0.99",value));
    }

    /** P061, DOI10.1038/s41586-023-06805-y, paragraph54: all five primary
     * DNA-methylome cell criteria are strict. mCCC is not generic CHH, and
     * neither it nor mCH/mCG is reconstructed from a coverage summary here.
     * The supplied final-read count and Bismark mapping rate must use the
     * author's intended units/denominator, which this paragraph does not define.
     */
    public static Assessment p061PrimaryMethylome(Double suppliedMCcc,Double suppliedMCh,
            Double suppliedMCg,Long suppliedTotalFinalReads,Double suppliedBismarkMappingRate) {
        fraction(suppliedMCcc);fraction(suppliedMCh);fraction(suppliedMCg);
        fraction(suppliedBismarkMappingRate);count(suppliedTotalFinalReads);
        var c=new LinkedHashMap<String,Decision>();
        c.put("supplied_overall_mCCC_strictly_below0.05",check(suppliedMCcc,()->suppliedMCcc<0.05));
        c.put("supplied_overall_mCH_strictly_below0.2",check(suppliedMCh,()->suppliedMCh<0.2));
        c.put("supplied_overall_mCG_strictly_above0.5",check(suppliedMCg,()->suppliedMCg>0.5));
        c.put("supplied_total_final_reads_strictly_above500000",check(suppliedTotalFinalReads,()->suppliedTotalFinalReads>500000));
        c.put("supplied_total_final_reads_strictly_below10000000",check(suppliedTotalFinalReads,()->suppliedTotalFinalReads<10000000));
        c.put("supplied_Bismark_mapping_rate_strictly_above0.5",check(suppliedBismarkMappingRate,()->suppliedBismarkMappingRate>0.5));
        return assessment(c);
    }

    /** P061 paragraph54 defines a cis-long-range contact as two anchors on the
     * same chromosome separated by strictly>2500bp. Coordinates are supplied
     * in one consistent convention. No contact calling/deduplication is done.
     */
    public static Assessment p061CisLongRangeContact(Boolean suppliedSameChromosome,
            Long suppliedFirstAnchor,Long suppliedSecondAnchor) {
        count(suppliedFirstAnchor);count(suppliedSecondAnchor);
        var c=new LinkedHashMap<String,Decision>();
        c.put("supplied_anchors_on_same_chromosome",check(suppliedSameChromosome,()->suppliedSameChromosome));
        Decision distance=Decision.UNASSESSABLE;
        if(suppliedFirstAnchor!=null&&suppliedSecondAnchor!=null)
            distance=BigInteger.valueOf(suppliedFirstAnchor).subtract(BigInteger.valueOf(suppliedSecondAnchor)).abs().compareTo(BigInteger.valueOf(2500))>0?Decision.PASS:Decision.FAIL;
        c.put("supplied_anchor_separation_strictly_above2500bp",distance);return assessment(c);
    }

    /** P061 paragraph54: the3C modality of snm3C-seq additionally needs strictly>50000
     * supplied cis-long-range contacts under the source definition. This
     * separate requirement must not be imposed on ordinary snmC-seq cells.
     */
    public static Assessment p061Snm3cContactCount(Long suppliedCisLongRangeContacts) {
        count(suppliedCisLongRangeContacts);
        return assessment(Map.of("supplied_cis_long_range_contacts_strictly_above50000",check(suppliedCisLongRangeContacts,()->suppliedCisLongRangeContacts>50000)));
    }

    /** P061 reports observed lambda non-conversion<0.01 for all samples.
     * PASS means consistency with that reported observation. The paragraph
     * does not declare it as an additional primary cell-selection criterion.
     */
    public static Assessment p061ReportedLambdaObservation(Double suppliedNonConversionFraction) {
        fraction(suppliedNonConversionFraction);
        return assessment(Map.of("reported_sample_lambda_nonconversion_strictly_below0.01",check(suppliedNonConversionFraction,()->suppliedNonConversionFraction<0.01)));
    }

    private static Decision check(Object evidence,BooleanSupplier predicate) {
        return evidence==null?Decision.UNASSESSABLE:predicate.getAsBoolean()?Decision.PASS:Decision.FAIL;
    }
    private static Assessment assessment(Map<String,Decision> criteria) {
        Decision result=criteria.containsValue(Decision.FAIL)?Decision.FAIL:criteria.containsValue(Decision.UNASSESSABLE)?Decision.UNASSESSABLE:Decision.PASS;
        return new Assessment(result,criteria);
    }
    private static void count(Long value) {if(value!=null&&value<0)throw new IllegalArgumentException("Negative supplied methylation/contact evidence count");}
    private static void fraction(Double value) {if(value!=null&&(!Double.isFinite(value)||value<0||value>1))throw new IllegalArgumentException("Supplied methylation/mapping/conversion fraction must be finite and in[0,1]");}
}
