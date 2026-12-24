/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import static org.jlinalg.cli.LdscCalibration.*;

/** Paper-specific inference conditional on prepared estimates. */
final class LdscInference {
    private LdscInference() {}

    static final Set<String> OPTIONS = Set.of("profile","input","replicates","adjustment","complete","out",
            "covariance","sampling","mapping");
    static final String HELP = """
            ldsc-tools inference --profile NAME --input TSV --out NEW
              p131  ID H2_Z COV_P  (requires --complete true)
                Strict Z > 7 and > 4, each followed by its own Bonferroni test of covariance.
              p140  ID FAMILY RATIO SE
                Fitted heritability ratio versus one. Use the SE of the fitted ratio.
              p140-delta  ID FAMILY ADJUSTED_H2 ADJUSTED_SE BASE_H2 BASE_SE COV
                Delta-method comparison requires the sampling covariance of the two estimates.
              r040  ID FAMILY TEST ESTIMATE SE REPORTED_P REPORTED_FDR
                TEST h2 or ratio uses the upper tail. TEST rg uses both tails. Null is zero.
              For p131 or p140-delta, optionally replace --input with all three options
                --covariance S.tsv --sampling V.tsv --mapping map.tsv
                Use raw genomicsem-tools ldsc matrices with 2 to 30 traits and matching labels.
                p131 map columns are ID TRAIT TARGET. Use one target and --complete true.
                p140-delta map columns are ID FAMILY ADJUSTED BASE.
                Inspect prepared.tsv for matrix-derived estimates. For published values use --input.
              Default --adjustment is scalar for p140 and p140-delta, reported for r040.
              For complete families only, use --adjustment bh-computed --complete true
              or (r040 only) --adjustment bh-reported --complete true.
              Inspect decisions.tsv and WARNINGS.md. SKIP3 needs available inputs.
              FAIL2 requires fixing the indicated columns, numeric values or options.
              See docs/literature/ldsc-inference.md for examples and limitations.
            """ + LdscWelch.HELP;

    private static final String SCREEN = "ID H2_Z COV_P";
    private static final String FIT = "ID FAMILY RATIO SE";
    private static final String DELTA = "ID FAMILY ADJUSTED_H2 ADJUSTED_SE BASE_H2 BASE_SE COV";
    private static final String TAILS = "ID FAMILY TEST ESTIMATE SE REPORTED_P REPORTED_FDR";
    private static final double ALPHA = .05;

    private static Double value(String field,String name) throws IOException {
        return absent(field) ? null : number(field,name);
    }

    private static Double probability(String field,String name) throws IOException {
        Double x = value(field,name);
        if (x != null && (x < 0 || x > 1)) throw new IOException(name + " must lie in [0,1]");
        return x;
    }

    private static Double error(String field) throws IOException {
        return absent(field) ? null : positive(field,"standard error");
    }

    private static List<String[]> read(Path file,String header) throws IOException {
        String[] columns = header.split(" ");
        List<String[]> result = new ArrayList<>();
        Set<String> ids = new HashSet<>();
        try (var rows = PhmTables.open(file,columns)) {
            for (var row : rows) {
                String[] fields = new String[columns.length];
                for (int i=0;i<fields.length;i++) fields[i] = PhmTables.field(row,columns[i]);
                if (!ids.add(identifier(fields[0]))) throw new IOException("Repeated ID " + fields[0]);
                result.add(fields);
            }
        }
        if (result.isEmpty()) throw new IOException("Provide at least one estimate");
        return result;
    }

    private static void screen(List<String[]> data,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        int n = data.size();
        Double[] scores = new Double[n], probabilities = new Double[n];
        int unknown = 0, missing = 0;
        for (int i=0;i<n;i++) {
            scores[i] = value(data.get(i)[1],"H2_Z");
            probabilities[i] = probability(data.get(i)[2],"COV_P");
            if (scores[i] == null) unknown++;
            if (probabilities[i] == null) missing++;
        }
        try (var out = VariantScoreAnalysis.output(dir,"decisions.tsv",
                (SCREEN + " Z_MIN TESTS THRESHOLD Decision Reason").split(" "))) {
            for (int cutoff : new int[]{7,4}) {
                int eligible = 0, retained = 0, skipped = 0;
                for (Double z : scores) if (z != null && z > cutoff) eligible++;
                Double threshold = unknown == 0 && eligible > 0 ? ALPHA / eligible : null;
                for (int i=0;i<n;i++) {
                    String decision = "SKIP", reason;
                    if (scores[i] == null) reason = "MISSING_Z";
                    else if (scores[i] <= cutoff) {
                        decision = "EXCLUDE";
                        reason = "LOW_Z";
                    } else if (unknown > 0) reason = "UNKNOWN_DENOMINATOR";
                    else if (probabilities[i] == null) reason = "MISSING_COV_P";
                    else if (probabilities[i] < threshold) {
                        decision = "INCLUDE";
                        retained++;
                        reason = "PASS";
                    } else {
                        decision = "EXCLUDE";
                        reason = "COV_P";
                    }
                    if (decision.equals("SKIP")) skipped++;
                    String[] v = data.get(i);
                    out.printRecord(v[0],v[1],v[2],cutoff,unknown == 0 ? eligible : "NA",cell(threshold),decision,reason);
                }
                String prefix = "z_gt_" + cutoff;
                if (unknown == 0) manifest.put(prefix+"_tests",eligible);
                manifest.put(prefix+"_included",retained);
                manifest.put(prefix+"_skipped",skipped);
            }
        }
        if (unknown > 0) warnings.add("SKIPPED covariance screening. Restore " + unknown
                + " missing Z scores to establish both test counts.");
        if (missing > 0) warnings.add("Missing covariance P for " + missing
                + " traits. Restore these values. Eligible traits still count toward the denominator.");
        warnings.add("Use all candidate traits and the reported heritability Z and covariance P."
                + " Do not use a genetic correlation as a probability. Z > 4 is a sensitivity screen.");
    }

    static double logTail(double z,boolean two) throws IOException {
        double p = Normal.cumulative(two ? -Math.abs(z) : -z,0,1,true,true);
        if (two) p += Math.log(2);
        if (!Double.isFinite(p)) throw new IOException("Normal tail outside numerical range");
        return Math.min(0,p);
    }

    private static double halfUnit(String s) {
        return .5 * new BigDecimal(s).ulp().doubleValue();
    }

    /** Check whether rounding all three printed numbers could explain the reported probability. */
    private static String precision(String[] v,double x,double se,double p,boolean two) throws IOException {
        double dx = halfUnit(v[3]), ds = halfUnit(v[4]), dp = halfUnit(v[5]);
        if (se <= ds || !Double.isFinite(Math.abs(x)+dx) || !Double.isFinite(se+ds)) return "UNRESOLVED";
        double lo = two ? Math.max(0,Math.abs(x)-dx) : x-dx;
        double hi = (two ? Math.abs(x) : x)+dx;
        double zMin = lo / (lo >= 0 ? se+ds : se-ds);
        double zMax = hi / (hi >= 0 ? se-ds : se+ds);
        double pMin = Math.exp(logTail(zMax,two)), pMax = Math.exp(logTail(zMin,two));
        return pMin <= p+dp && pMax >= p-dp ? "COMPATIBLE" : "CONFLICT";
    }

    private static final class Estimate {
        final String[] raw;
        final String family;
        Double estimate, se, z, p, logP, printed, adjusted;
        String issue = "OK", rounding = "NA";

        Estimate(String[] v,String header) throws IOException {
            raw = v;
            family = identifier(v[1]);
            boolean tail = header.equals(TAILS);
            boolean two = !tail || v[2].equals("rg");
            if (tail) {
                if (!Set.of("h2","ratio","rg").contains(v[2])) throw new IOException("Unknown TEST " + v[2]);
                estimate = value(v[3],"ESTIMATE");
                se = error(v[4]);
                printed = probability(v[5],"REPORTED_P");
                adjusted = probability(v[6],"REPORTED_FDR");
            } else if (header.equals(FIT)) {
                estimate = value(v[2],"RATIO");
                se = error(v[3]);
            } else delta(v);
            if (estimate == null || se == null) {
                if (issue.equals("OK")) issue = "MISSING_ESTIMATE_OR_SE";
                return;
            }
            double difference = tail ? estimate : 1-estimate;
            z = checked(difference/se,difference == 0);
            logP = logTail(z,two);
            p = Math.exp(logP);
            if (tail && printed != null) rounding = precision(v,estimate,se,printed,two);
        }

        private void delta(String[] v) throws IOException {
            Double a = value(v[2],"ADJUSTED_H2"), sa = error(v[3]);
            Double b = value(v[4],"BASE_H2"), sb = error(v[5]);
            Double covariance = value(v[6],"COV");
            if (covariance == null) {
                issue = "MISSING_COVARIANCE";
                return;
            }
            if (a == null || b == null || sa == null || sb == null) return;
            if (b == 0) {
                issue = "ZERO_DENOMINATOR";
                return;
            }
            double bound = checked(sa*sb,false);
            if (Math.abs(covariance) > bound + Math.ulp(bound))
                throw new IOException("Sampling covariance exceeds SE product for " + v[0]);
            double rho = Math.copySign(Math.min(1,Math.abs(covariance)/bound),covariance);
            estimate = checked(a/b,a == 0);
            // Factor the covariance matrix to avoid cancellation at high dependence.
            double weighted = checked(estimate*sb,estimate == 0);
            double numerator = Math.hypot(sa-weighted*rho,weighted*Math.sqrt((1-rho)*(1+rho)));
            if (numerator == 0) issue = "ZERO_RATIO_SE";
            else se = checked(numerator/Math.abs(b),false);
        }
    }

    private static void adjust(List<Estimate> group,boolean computed) {
        // Refuse to shrink a multiple-testing family when a member is unavailable.
        for (Estimate e : group) {
            e.adjusted = null;
            if ((computed ? e.p : e.printed) == null) {
                for (Estimate other : group) {
                    other.adjusted = null;
                    if (other.issue.equals("OK")) other.issue = "INCOMPLETE_FAMILY";
                }
                return;
            }
        }
        group.sort(Comparator.comparingDouble(e -> computed ? e.p : e.printed));
        double best = 1;
        for (int i=group.size()-1;i>=0;i--) {
            Estimate e = group.get(i);
            double raw = computed ? e.p : e.printed;
            best = Math.min(best,raw * ((double)group.size()/(i+1)));
            e.adjusted = best;
        }
    }

    private static void comparisons(List<String[]> data,String header,String method,Path dir,
                                    Map<String,Object> manifest,List<String> warnings) throws IOException {
        var estimates = new ArrayList<Estimate>();
        var groups = new LinkedHashMap<String,List<Estimate>>();
        int conflicts = 0, outside = 0;
        for (String[] v : data) {
            Estimate e;
            try {
                e = new Estimate(v,header);
            } catch (IOException ex) {
                throw new IOException("Check ID " + v[0] + ". " + ex.getMessage(),ex);
            }
            if (e.rounding.equals("CONFLICT")) conflicts++;
            if (header.equals(TAILS) && v[2].equals("rg") && e.estimate != null && Math.abs(e.estimate) > 1)
                outside++;
            estimates.add(e);
            groups.computeIfAbsent(e.family,k -> new ArrayList<>()).add(e);
        }
        if (method.startsWith("bh-")) {
            for (List<Estimate> group : groups.values()) adjust(group,method.equals("bh-computed"));
            warnings.add("BH uses each complete FAMILY separately. Confirm membership and the raw P source."
                    + " Do not recompute BH on significant-only tables.");
        } else if (method.equals("scalar")) {
            for (Estimate e : estimates) e.adjusted = e.p;
            warnings.add("Scalar adjustment leaves P unchanged, as in the P140 script."
                    + " For a separate complete-family analysis use --adjustment bh-computed --complete true.");
        } else {
            warnings.add("Decisions use REPORTED_FDR. Check the original family and unrounded estimates."
                    + " Computed P is shown for comparison.");
        }
        boolean delta = header.equals(DELTA);
        if (delta) warnings.add("Delta approximation only. Verify the covariance of the fitted estimates and"
                + " check the stability of the baseline heritability before interpreting a ratio.");
        if (conflicts > 0) warnings.add("CONFLICT for " + conflicts + " P values beyond displayed precision."
                + " Check PRECISION and request unrounded statistics. Reported values are retained.");
        if (outside > 0) warnings.add(outside + " genetic correlations outside [-1,1] were retained."
                + " Check uncertainty and model stability.");
        String output = header + (delta ? " RATIO SE" : "")
                + " Z P NEG_LOG10_P ADJUSTED SOURCE Decision Reason PRECISION";
        int skipped = 0, included = 0;
        try (var out = VariantScoreAnalysis.output(dir,"decisions.tsv",output.split(" "))) {
            for (Estimate e : estimates) {
                var fields = new ArrayList<Object>(List.of(e.raw));
                if (delta) {
                    fields.add(cell(e.estimate));
                    fields.add(cell(e.se));
                }
                String decision;
                if (e.adjusted == null || e.z == null) {
                    decision = "SKIP";
                    skipped++;
                    if (e.issue.equals("OK")) e.issue = "MISSING_REPORTED_FDR";
                } else if (e.adjusted < ALPHA) {
                    decision = "INCLUDE";
                    included++;
                } else decision = "EXCLUDE";
                Collections.addAll(fields,cell(e.z),cell(e.p),e.logP == null ? "NA" : -e.logP/Math.log(10),
                        cell(e.adjusted),method,decision,e.issue,e.rounding);
                out.printRecord(fields.toArray());
            }
        }
        if (skipped > 0) warnings.add("SKIPPED " + skipped + " comparisons. See Reason in decisions.tsv."
                + " Supply the missing estimates, covariance, family probabilities or reported FDR.");
        manifest.put("adjustment",method);
        manifest.put("families",groups.size());
        manifest.put("included",included);
        manifest.put("skipped",skipped);
        manifest.put("rounding_conflicts",conflicts);
        manifest.put("rg_outside_bounds",outside);
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        String profile = FollowupSupport.required(opts,"profile");
        manifest.put("profile",profile);
        boolean matrices = LdscInferenceMatrices.requested(opts,profile);
        if (profile.equals("p203")) {
            if (opts.containsKey("adjustment") || opts.containsKey("complete"))
                throw new IOException("P203 uses only --input and optional --replicates");
            LdscWelch.run(opts,dir,manifest,warnings);
            return;
        }
        if (opts.containsKey("replicates")) throw new IOException("Only P203 uses --replicates");
        String header = switch (profile) {
            case "p131" -> SCREEN;
            case "p140" -> FIT;
            case "p140-delta" -> DELTA;
            case "r040" -> TAILS;
            default -> throw new IOException("Choose --profile p131, p140, p140-delta, r040 or p203");
        };
        boolean tails = header.equals(TAILS);
        String method = opts.getOrDefault("adjustment",tails ? "reported" : "scalar");
        if (header.equals(SCREEN) && opts.containsKey("adjustment"))
            throw new IOException("P131 uses its two fixed Bonferroni screens");
        if (!(tails ? Set.of("reported","bh-computed","bh-reported") : Set.of("scalar","bh-computed")).contains(method))
            throw new IOException("Invalid adjustment for " + profile);
        boolean complete = PhmTables.flag(opts,"complete",false);
        if ((header.equals(SCREEN) || method.startsWith("bh-")) && !complete)
            throw new VariantScoreAnalysis.Unavailable("Supply every tested trait or family member."
                    + " Confirm with --complete true only for complete inputs.");
        var hashes = new LinkedHashMap<String,String>();
        var input = matrices ? null : PhmTables.input(opts,"input");
        var data = matrices ? LdscInferenceMatrices.prepare(opts,header.equals(SCREEN),dir,hashes,warnings)
                : read(input.path(),header);
        if (header.equals(SCREEN)) screen(data,dir,manifest,warnings);
        else comparisons(data,header,method,dir,manifest,warnings);
        if (matrices) {
            for (var entry : hashes.entrySet())
                if (!entry.getValue().equals(FollowupSupport.hash(Path.of(entry.getKey()))))
                    throw new IOException("Input changed during analysis. Restore " + entry.getKey());
            manifest.put("matrix_inputs_sha256",hashes);
            manifest.put("estimate_source","raw_ldsc_matrices");
        } else {
            input.check();
            manifest.put("input_sha256",input.sha256());
        }
        manifest.put("rows",data.size());
        manifest.put("complete_declared",complete);
        manifest.put("alpha",ALPHA);
    }
}
