/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.math.BigDecimal;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.OptionalDouble;

/** Explicit, source-reported per-allele criteria; this class is not a variant caller.
 * Missing evidence stays unassessable. No VCF row is dropped or original FILTER changed.
 * Caller-derived AF is accepted literally; AD fractions are a separate calculation.
 */
public final class SomaticPaperCriteria {
    private SomaticPaperCriteria() { }

    public enum Decision { PASS, FAIL, UNASSESSABLE }
    public record Assessment(Decision decision, Map<String, Decision> criteria) {
        public Assessment { criteria=java.util.Collections.unmodifiableMap(new LinkedHashMap<>(criteria)); }
    }

    /** AD fraction with the explicitly supplied ref+alt denominator, not VCF DP or fitted AF.
     * A zero denominator is unavailable. Overflow and invalid counts are refused.
     */
    public static OptionalDouble alleleDepthFraction(long referenceReads,long alternateReads) {
        count(referenceReads);count(alternateReads);
        long denominator=Math.addExact(referenceReads,alternateReads);
        return denominator==0?OptionalDouble.empty():OptionalDouble.of((double)alternateReads/denominator);
    }

    /** P042, DOI 10.1038/s41586-025-09812-3, Methods/Genomic analysis and interpretation.
     * All five comparisons are inclusive, including the reported tumor AF <= 5%.
     * The paper does not establish which MQ summary was used. Supply that evidence
     * explicitly; do not substitute GATK MBQ/MMQ, PoN membership or POPAF for it.
     * These metrics do not reconstruct CancerVision or reconcile the two callers.
     */
    public static Assessment p042Metrics(Long tumorAlternateReads,Long normalAlternateReads,
            Double reportedMappingQuality,Double tumorAlleleFraction,Double panelPopulationAlleleFrequency) {
        return p042ExactMetrics(tumorAlternateReads, normalAlternateReads,
                decimal(reportedMappingQuality, 255, "reported mapping quality"),
                decimal(tumorAlleleFraction, 1, "tumor allele fraction"),
                decimal(panelPopulationAlleleFrequency, 1, "panel population allele frequency"));
    }

    private static BigDecimal decimal(Double value, double max, String name) {
        bounded(value, max, name);
        return value == null ? null : BigDecimal.valueOf(value);
    }

    private static void validate(BigDecimal value, int max, String field) {
        if (value != null && (value.signum() < 0 || value.compareTo(BigDecimal.valueOf(max)) > 0))
            throw new IllegalArgumentException(field + " must be between 0 and " + max);
    }

    /** P042 using the full decimal precision of supplied TSV evidence.
     * Criteria retain input metric order. Missing values are represented by null.
     */
    public static Assessment p042ExactMetrics(Long tumorAlternateReads, Long normalAlternateReads,
            BigDecimal reportedMappingQuality, BigDecimal tumorAlleleFraction,
            BigDecimal panelPopulationAlleleFrequency) {
        if (tumorAlternateReads != null) count(tumorAlternateReads);
        if (normalAlternateReads != null) count(normalAlternateReads);
        validate(reportedMappingQuality, 255, "mq");
        validate(tumorAlleleFraction, 1, "tumor_vaf");
        validate(panelPopulationAlleleFrequency, 1, "panel_af");
        var criteria=new LinkedHashMap<String,Decision>();
        criteria.put("tumor_alternate_reads_at_least_2",check(tumorAlternateReads,()->tumorAlternateReads>=2));
        criteria.put("normal_alternate_reads_at_most_1",check(normalAlternateReads,()->normalAlternateReads<=1));
        criteria.put("reported_mapping_quality_at_least_15",check(reportedMappingQuality,()->reportedMappingQuality.compareTo(BigDecimal.valueOf(15)) >= 0));
        criteria.put("tumor_allele_fraction_at_most_0.05",check(tumorAlleleFraction,()->tumorAlleleFraction.compareTo(BigDecimal.valueOf(5, 2)) <= 0));
        criteria.put("panel_population_allele_frequency_at_most_0.01",check(panelPopulationAlleleFrequency,()->panelPopulationAlleleFrequency.compareTo(BigDecimal.valueOf(1, 2)) <= 0));
        return assessment(criteria);
    }

    /** P144, DOI 10.1038/s41588-025-02374-0, mitochondrial nucleotide-site criteria.
     * This explicitly evaluates a SINGLE one-based mitochondrial nucleotide site;
     * it does not infer a contig/build or define overlap semantics for indels.
     * Intersection with the original in-house mpileup caller must be supplied,
     * not inferred from Mutect2 PASS. The original in-house caller is not implemented.
     */
    public static Assessment p144NucleotideSite(long oneBasedMitochondrialPosition,
            Double tumorHeteroplasmy,Double normalHeteroplasmy,Long tumorAlternateForwardReads,
            Long tumorAlternateReverseReads,Boolean inHouseCallerIntersection) {
        if(oneBasedMitochondrialPosition<1)throw new IllegalArgumentException("Require an explicit positive one-based mitochondrial nucleotide position");
        bounded(tumorHeteroplasmy,1,"tumor heteroplasmy");bounded(normalHeteroplasmy,1,"normal heteroplasmy");
        if(tumorAlternateForwardReads!=null)count(tumorAlternateForwardReads);
        if(tumorAlternateReverseReads!=null)count(tumorAlternateReverseReads);
        var criteria=new LinkedHashMap<String,Decision>();
        boolean blacklisted=oneBasedMitochondrialPosition>=513&&oneBasedMitochondrialPosition<=525
                ||oneBasedMitochondrialPosition>=3105&&oneBasedMitochondrialPosition<=3109;
        criteria.put("outside_reported_inclusive_blacklisted_sites",blacklisted?Decision.FAIL:Decision.PASS);
        criteria.put("tumor_heteroplasmy_strictly_above_0.05",check(tumorHeteroplasmy,()->tumorHeteroplasmy>0.05));
        criteria.put("normal_heteroplasmy_strictly_below_0.01",check(normalHeteroplasmy,()->normalHeteroplasmy<0.01));
        criteria.put("tumor_alternate_forward_reads_at_least_2",check(tumorAlternateForwardReads,()->tumorAlternateForwardReads>=2));
        criteria.put("tumor_alternate_reverse_reads_at_least_2",check(tumorAlternateReverseReads,()->tumorAlternateReverseReads>=2));
        criteria.put("reported_in_house_caller_intersection",check(inHouseCallerIntersection,()->inHouseCallerIntersection));
        return assessment(criteria);
    }

    private static Decision check(Object evidence,java.util.function.BooleanSupplier predicate) {
        return evidence==null?Decision.UNASSESSABLE:predicate.getAsBoolean()?Decision.PASS:Decision.FAIL;
    }
    private static Assessment assessment(Map<String,Decision> criteria) {
        Decision decision=criteria.containsValue(Decision.FAIL)?Decision.FAIL:
                criteria.containsValue(Decision.UNASSESSABLE)?Decision.UNASSESSABLE:Decision.PASS;
        return new Assessment(decision,criteria);
    }
    private static void count(long value) {if(value<0)throw new IllegalArgumentException("Read counts must be nonnegative");}
    private static void bounded(Double value,double maximum,String name) {
        if(value!=null&&(!Double.isFinite(value)||value<0||value>maximum))
            throw new IllegalArgumentException("Invalid finite "+name+" domain");
    }
}
