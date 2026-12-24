/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.meta.GwamaMath;
import org.jlinalg.meta.GwamaMath.Result;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.GwamaNative.*;
import static org.jlinalg.cli.PhmTables.*;

/** Keep marker selection, model fitting and the original cohort contributions auditable. */
final class GwamaPool {
    private static final Pattern ALLELE = Pattern.compile("[ACGT]+");
    private static final String NA = "NA";
    private final Settings settings;
    private final Map<Study,Double> intercepts = new HashMap<>();
    private final Set<String> members = new HashSet<>();
    private final List<Row> rows = new ArrayList<>();
    private record Study(String trait, String stratum, String cohort) {}
    private record Row(String cohort, String ea, String nea, double beta, double se, Double intercept,
                       double adjusted, Double quality, Long mac, String qc) {
        boolean keep() { return !qc.startsWith("EXCLUDE"); }
    }
    private Double maf, leadQ;
    private long count, groups, outputs, excluded, filtered, sensitivity, singleton, swaps,
            palindromic, underflow, zeroQp, overflow, negativeQ, nonfiniteI2, discordant;
    private double maxTailDifference;

    GwamaPool(Settings settings) { this.settings = settings; }

    private static double fraction(CSVRecord row, String column, double max) throws IOException {
        double value = number(row,column);
        if (value < 0 || value > max)
            throw new IOException("Check " + column + " at row " + row.getRecordNumber());
        return value == 0 ? 0 : value;
    }

    void add(Key key, CSVRecord r) throws IOException {
        String cohort = label(r,"cohort");
        if (!members.add(cohort)) throw new IOException("Duplicate cohort " + cohort + " for " + key);
        String ea = label(r,"ea"), nea = label(r,"nea");
        if (!ALLELE.matcher(ea).matches() || !ALLELE.matcher(nea).matches() || ea.equals(nea))
            throw new IOException("Supply two distinct uppercase DNA alleles at row " + r.getRecordNumber());
        Double quality = null;
        Long mac = null;
        String qc = "PREFILTERED";
        if (settings.p074()) {
            double groupMaf = fraction(r,"maf",.5);
            Double q = field(r,"lead_q").equals(NA) ? null : fraction(r,"lead_q",1);
            if (!rows.isEmpty() && (maf != groupMaf || !Objects.equals(leadQ,q)))
                throw new IOException("Supply a consistent aggregate maf and lead_q for " + key);
            maf = groupMaf;
            leadQ = q;
        }
        if (settings.studyQc()) {
            quality = fraction(r,"imputation_quality",1);
            try {
                mac = Long.valueOf(field(r,"mac"));
                if (mac < 0) throw new NumberFormatException();
            } catch (NumberFormatException e) {
                throw new IOException("Supply nonnegative integer mac at row " + r.getRecordNumber());
            }
            qc = quality <= .3 ? (mac < 10 ? "EXCLUDE_QUALITY_MAC" : "EXCLUDE_QUALITY")
                    : mac < 10 ? "EXCLUDE_MAC" : "PASS";
        }
        double beta, se;
        if (settings.scale().equals("or")) {
            double odds = number(r,"or"), lower = number(r,"lower95");
            if (!(lower > 0 && lower < odds)) throw new IOException("Require 0 < lower95 < or for " + key);
            beta = Math.log(odds);
            se = GwamaMath.logOddsStandardError(odds,lower);
        } else {
            beta = number(r,"beta");
            se = number(r,"se");
            if (se <= 0) throw new IOException("Supply a positive SE at row " + r.getRecordNumber());
        }
        double adjusted = se;
        Double intercept = null;
        if (settings.ldsc()) {
            intercept = number(r,"ldsc_intercept");
            var study = new Study(key.trait(), key.stratum(), cohort);
            Double previous = intercepts.putIfAbsent(study,intercept);
            if (previous != null && !previous.equals(intercept))
                throw new IOException("Inconsistent LDSC intercept for " + study);
            adjusted = GwamaMath.inflateStandardError(se, intercept);
        }
        rows.add(new Row(cohort,ea,nea,beta,se,intercept,adjusted,quality,mac,qc));
        count++;
    }

    private static Object show(Object value) { return value == null ? NA : value; }

    private static boolean swap(Key key, Row ref, Row row) throws IOException {
        if (ref.ea.equals(row.ea) && ref.nea.equals(row.nea)) return false;
        if (ref.ea.equals(row.nea) && ref.nea.equals(row.ea)) return true;
        throw new IOException("Check assembly, strand and ordered alleles for " + key + " in " + row.cohort);
    }

    void finish(Key key, TableWriter results, TableWriter decisions, TableWriter audit) throws IOException {
        groups++;
        int n = 0;
        Row ref = null;
        for (Row row : rows) if (row.keep()) {
            if (ref == null) ref = row;
            n++;
        }
        excluded += rows.size() - n;
        boolean retain = !settings.p074() || GwamaMath.retainP074(maf,n);
        boolean sensitive = retain && settings.p074() && leadQ != null && GwamaMath.randomSensitivityP074(leadQ);
        String reason = n == 0 ? "NO_ELIGIBLE_COHORT" : !retain ? "INSUFFICIENT_STUDIES"
                : !settings.p074() ? "REQUESTED" : leadQ == null ? "NOT_LEAD"
                : sensitive ? "LEAD_SENSITIVITY" : "LEAD_ABOVE_OR_AT_CUTOFF";
        decisions.printRecord(key.trait(),key.marker(),key.stratum(),rows.size(),n,
                show(maf),show(leadQ),retain,sensitive,reason);
        if (sensitive) sensitivity++;
        if (!retain) filtered++;
        if (retain && n == 1) singleton++;
        boolean palindrome = ref != null && ref.ea.length() == 1 && ref.nea.length() == 1
                && Set.of("AT","TA","CG","GC").contains(ref.ea + ref.nea);
        if (palindrome) palindromic++;
        double[] beta = new double[n], se = new double[n];
        int i = 0;
        for (Row row : rows) if (row.keep()) {
            boolean flip = swap(key,ref,row);
            if (flip) swaps++;
            beta[i] = flip ? -row.beta : row.beta;
            se[i++] = row.adjusted;
        }
        Result fixed = null, random = null;
        if (retain && !settings.model().equals("random"))
            fixed = emit(results,key,ref,beta,se,false,palindrome);
        if (sensitive || settings.model().equals("both") || settings.model().equals("random"))
            random = emit(results,key,ref,beta,se,true,palindrome);
        for (Row row : rows) {
            boolean used = row.keep();
            boolean flip = used && swap(key,ref,row);
            audit.printRecord(key.trait(),key.marker(),key.stratum(),row.cohort,row.ea,row.nea,row.beta,row.se,
                    show(row.intercept), used ? flip : NA, used ? (flip ? -row.beta : row.beta) : NA,
                    row.adjusted,row.qc,show(row.quality),show(row.mac),
                    used && fixed != null ? 1 / (row.adjusted * row.adjusted) : NA,
                    used && random != null ? 1 / (row.adjusted * row.adjusted + random.tauSquared()) : NA);
        }
        rows.clear();
        members.clear();
    }

    private Result emit(TableWriter out, Key k, Row ref, double[] beta, double[] se,
                        boolean random, boolean palindrome) throws IOException {
        Result r;
        try {
            r = GwamaMath.fit(beta, se, random ? GwamaMath.Model.DERSIMONIAN_LAIRD : GwamaMath.Model.FIXED_EFFECT,
                    settings.lambda());
        } catch (ArithmeticException ex) {
            throw new IOException("Failed to fit " + k + ". " + ex.getMessage(), ex);
        }
        boolean odds = !settings.scale().equals("beta");
        // Separate stable upper tails from the source's historical approximations.
        double z = Math.abs(r.z()) / Math.sqrt(Math.max(1,settings.lambda()));
        double logP = z == 0 ? 0 : Math.log(2) + jdistlib.Normal.cumulative(z,0,1,false,true);
        double normalP = Math.exp(logP);
        Object logQ = NA;
        if (r.studies() > 1 && r.q() >= 0)
            logQ = -jdistlib.ChiSquare.cumulative(r.q(),r.studies()-1,false,true) / Math.log(10);
        maxTailDifference = Math.max(maxTailDifference,Math.abs(normalP-r.pValue()));
        if ((r.pValue() < 5e-8) != (normalP < 5e-8)) discordant++;
        out.printRecord(k.trait(),k.marker(),k.stratum(),ref.ea,ref.nea,random ? "random" : "fixed",r.studies(),
                r.beta(),r.standardError(),r.lower95Beta(),r.upper95Beta(),r.z(),r.pValue(),r.negativeLog10P(),
                r.q(),r.qPValue(),r.iSquared(),r.tauSquared(), odds ? r.oddsRatio() : NA,
                odds ? r.oddsRatioStandardError() : NA, odds ? r.lower95OddsRatio() : NA,
                odds ? r.upper95OddsRatio() : NA,r.pValueUnderflow(),odds && r.oddsRatioOverflow(),palindrome,
                normalP,-logP / Math.log(10),logQ);
        outputs++;
        if (r.pValueUnderflow()) underflow++;
        if (r.qPValue() == 0) zeroQp++;
        if (odds && r.oddsRatioOverflow()) overflow++;
        if (r.q() < 0) negativeQ++;
        if (!Double.isFinite(r.iSquared())) nonfiniteI2++;
        return r;
    }

    void report(Map<String,Object> manifest, List<String> warnings) {
        manifest.put("input_rows",count);
        manifest.put("marker_groups",groups);
        manifest.put("fits",outputs);
        manifest.put("excluded_study_rows",excluded);
        manifest.put("excluded_groups",filtered);
        manifest.put("sensitivity_fits",sensitivity);
        manifest.put("allele_swaps",swaps);
        manifest.put("sorted",settings.sorted());
        warnings.add("Confirm independent participants, matching builds, effect units and a common strand. "
                + "Inspect contributions.tsv and decisions.tsv before using pooled results.");
        if (outputs > 0) {
            manifest.put("maximum_absolute_normal_p_difference",maxTailDifference);
            manifest.put("discordant_at_5e_8",discordant);
            warnings.add("GWAMA uses an approximate association tail. Compare p with normal_p, especially near a cutoff. "
                    + discordant + " fits differ at P < 5e-8. Use the separate log tails to investigate rounding.");
        }
        if (settings.ldsc()) warnings.add("Confirm input SEs were unadjusted. Only intercepts above 1 inflate SEs.");
        if (settings.lambda() > 1) warnings.add("Output correction changes association P and its log only. Z and SE remain unadjusted for output lambda.");
        if (settings.p074()) {
            manifest.put("sensitivity_threshold",0.05/261);
            warnings.add("P074 requires verified aggregate MAF and independently selected leads. "
                    + "Use the reported lead q value, not the fitted Q-test P. Check strata and the 261-lead family.");
            if (!settings.studyQc()) warnings.add("Confirm input cohorts already passed the P074 imputation quality and MAC filters.");
            if (filtered > 0 || excluded > 0) warnings.add(excluded + " contributions and " + filtered
                    + " marker groups excluded. Check study_qc and reason in the two ledgers.");
            if (outputs == 0) warnings.add("No retained markers. Check MAF, study counts and study QC before interpreting the empty result.");
        }
        if (palindromic > 0) warnings.add(palindromic + " palindromic groups. Verify strand and effect allele using study records.");
        if (singleton > 0) warnings.add(singleton + " single-cohort groups. Heterogeneity cannot be interpreted.");
        if (nonfiniteI2 > 0) warnings.add(nonfiniteI2 + " undefined I2 values. Source nonfinite values are preserved.");
        if (negativeQ > 0) warnings.add(negativeQ + " negative Q values from roundoff. Check numerical cancellation.");
        if (underflow > 0 || zeroQp > 0) warnings.add(underflow + " association P and " + zeroQp
                + " Q-test P values rounded to zero. Do not interpret them as exact probabilities.");
        if (overflow > 0) warnings.add(overflow + " odds-ratio transforms overflowed. Use the log-odds scale.");
    }
}
