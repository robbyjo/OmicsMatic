/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.LdscCalibration.*;

/** Concordance of GWAS summary estimates, grouped by family and comparison. */
final class LdscConcordance {
    private LdscConcordance() {}
    static final Set<String> OPTIONS = Set.of("input","out","profile","complete","scores");
    static final String HELP = """
            ldsc-tools concordance --profile NAME --input TSV --out NEW
              paired       FAMILY COMPARISON ID X X_SE Y Y_SE [REPORTED_P]
                Provide matched rows. Each comparison uses its own complete pairs.
                Differences are Y minus X. The descriptive ratio is Y divided by X.
              capture      ID KIND OBSERVED_H2 LIABILITY_H2  plus --scores TSV with ID R2
                Supply binary or quantitative KIND. Use fractions, not percentages.
              x-autosome   COHORT TRAIT FX FX_SE FA FA_SE MX MX_SE MA MA_SE
                           F_LDSC F_LDSC_SE M_LDSC M_LDSC_SE
                F and M are female and male. X and A denote GENESIS X and autosomes.
                Use the same units throughout. --complete true enables cohort-specific BH.
              Check WARNINGS.md and analysis-status.json. Restore missing inputs after SKIP3.
              After FAIL2 fix the named values or duplicate IDs and use a fresh directory.
              Study crosswalk and limitations in docs/literature/ldsc-concordance.md.
            """;
    private static final String PAIRED = "FAMILY COMPARISON ID X X_SE Y Y_SE";
    private static final String SUMMARY = "FAMILY COMPARISON N SKIPPED R P MEAN_DIFFERENCE MEDIAN_RATIO "
            + "MEAN_RATIO LOWER HIGHER EQUAL RATIO_N MEAN_X MEAN_Y RMSE NEG_LOG10_P Status Reason";

    static String label(CSVRecord row,String name) throws IOException {
        String s = PhmTables.field(row,name);
        if (absent(s) || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check " + name + " at row " + row.getRecordNumber());
        return s;
    }

    static Double value(CSVRecord row,String name) throws IOException {
        String s = PhmTables.field(row,name);
        if (absent(s)) return null;
        return name.endsWith("_SE") ? positive(s,name) : number(s,name);
    }

    static Double ratio(Double y,Double x) throws IOException {
        return x == null || y == null || x == 0 ? null : checked(y/x,y == 0);
    }

    private record Pair(double x,double y) {}
    private record Key(String family,String comparison) {}

    static final class Groups {
        private final Map<Key,List<Pair>> groups = new LinkedHashMap<>();

        void add(String family,String comparison,Double x,Double y) {
            List<Pair> pairs = groups.computeIfAbsent(new Key(family,comparison),k -> new ArrayList<>());
            pairs.add(x == null || y == null ? null : new Pair(x,y));
        }

        void write(Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
            int skipped = 0, missing = 0;
            try (var out = VariantScoreAnalysis.output(dir,"summary.tsv",SUMMARY.split(" "))) {
                for (var entry : groups.entrySet()) {
                    var complete = entry.getValue().stream().filter(Objects::nonNull).toList();
                    int excluded = entry.getValue().size()-complete.size();
                    missing += excluded;
                    if (!summarize(entry.getKey(),complete,excluded,out)) skipped++;
                }
            }
            manifest.put("comparisons",groups.size());
            manifest.put("missing_pairs",missing);
            manifest.put("correlations_skipped",skipped);
            if (missing > 0 || skipped > 0) warnings.add("SKIPPED " + missing + " missing pairs and " + skipped
                    + " correlations. Check N, SKIPPED and Reason. Restore missing estimates before comparing cohorts.");
            warnings.add("Pearson P uses an unweighted two-sided test assuming independent pairs."
                    + " Overlapping traits and trait pairs may violate that assumption. Verify units and ascertainment."
                    + " The mean ratio is the mean of individual Y/X ratios over nonzero X.");
        }
    }

    private static boolean summarize(Key key,List<Pair> pairs,int skipped,VariantScoreAnalysis.TableWriter out)
            throws IOException {
        int n = pairs.size(), lower = 0, higher = 0;
        Double mx = null, my = null, diff = null, rmse = null, mean = null, median = null;
        Double r = null, p = null, log10 = null;
        var ratios = new ArrayList<Double>();
        String reason = "TOO_FEW_PAIRS";
        if (n > 0) {
            mx = checked(pairs.stream().mapToDouble(Pair::x).average().orElseThrow(),true);
            my = checked(pairs.stream().mapToDouble(Pair::y).average().orElseThrow(),true);
            diff = checked(pairs.stream().mapToDouble(v -> v.y-v.x).average().orElseThrow(),true);
            double norm = 0, maxDx = 0, maxDy = 0;
            for (Pair v : pairs) {
                if (v.y < v.x) lower++;
                if (v.y > v.x) higher++;
                if (v.x != 0) ratios.add(ratio(v.y,v.x));
                norm = Math.hypot(norm,v.y-v.x);
                maxDx = Math.max(maxDx,Math.abs(v.x-mx));
                maxDy = Math.max(maxDy,Math.abs(v.y-my));
            }
            rmse = checked(norm/Math.sqrt(n),true);
            if (!ratios.isEmpty()) {
                ratios.sort(Double::compare);
                int m = ratios.size();
                median = ratios.get((m-1)/2)/2 + ratios.get(m/2)/2;
                mean = checked(ratios.stream().mapToDouble(Double::doubleValue).average().orElseThrow(),true);
            }
            if (n >= 3) {
                // Scale centered values before summing cross-products. Constant columns have no correlation.
                Pair first = pairs.get(0);
                if (pairs.stream().allMatch(v -> v.x == first.x) || pairs.stream().allMatch(v -> v.y == first.y))
                    reason = "CONSTANT";
                else {
                    double xx = 0, xy = 0, yy = 0;
                    for (Pair v : pairs) {
                        double a = (v.x-mx)/maxDx, b = (v.y-my)/maxDy;
                        xx += a*a;
                        xy += a*b;
                        yy += b*b;
                    }
                    double corr = checked(xy/Math.sqrt(xx*yy),true);
                    r = Math.max(-1,Math.min(1,corr));
                    if (Math.abs(r) == 1) {
                        p = 0.0;
                        log10 = Double.POSITIVE_INFINITY;
                    } else {
                        double t = Math.abs(r)*Math.sqrt((n-2.)/((1-r)*(1+r)));
                        double lp = Math.min(0,Math.log(2)+jdistlib.T.cumulative(-t,n-2,true,true));
                        if (Double.isNaN(lp)) throw new IOException("Undefined Pearson P for " + key);
                        p = Math.exp(lp);
                        log10 = -lp/Math.log(10);
                    }
                    reason = "OK";
                }
            }
        }
        out.printRecord(key.family,key.comparison,n,skipped,cell(r),cell(p),cell(diff),cell(median),cell(mean),
                lower,higher,n-lower-higher,ratios.size(),cell(mx),cell(my),cell(rmse),cell(log10),
                r == null ? "SKIP" : "OK",reason);
        return r != null;
    }

    // Decimal inputs such as 0.4 and 0.3 differ by exactly the cutoff.
    private static boolean aboveThreshold(double x,double y) {
        return java.math.BigDecimal.valueOf(y).subtract(java.math.BigDecimal.valueOf(x)).abs()
                .compareTo(java.math.BigDecimal.valueOf(.1)) > 0;
    }

    private static void paired(Path path,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        var groups = new Groups();
        var seen = new HashSet<List<String>>();
        int zero = 0, reported = 0;
        String fields = PAIRED + " REPORTED_P DIFFERENCE RATIO GAP_GT_0_1 REPORTED_LT_0_05 Status Reason";
        try (var table = PhmTables.open(path,PAIRED.split(" "));
             var out = VariantScoreAnalysis.output(dir,"pairs.tsv",fields.split(" "))) {
            for (var row : table) {
                String family = label(row,"FAMILY"), name = label(row,"COMPARISON"), id = label(row,"ID");
                if (!seen.add(List.of(family,name,id))) throw new IOException("Duplicate pair " + id + " in " + name);
                Double x = value(row,"X"), y = value(row,"Y"), sx = value(row,"X_SE"), sy = value(row,"Y_SE");
                Double p = row.isMapped("REPORTED_P") ? value(row,"REPORTED_P") : null;
                if (p != null) {
                    if (p < 0 || p > 1) throw new IOException("REPORTED_P outside [0,1] for " + id);
                    reported++;
                }
                groups.add(family,name,x,y);
                boolean ok = x != null && y != null;
                Double delta = ok ? checked(y-x,true) : null;
                if (ok && x == 0) zero++;
                out.printRecord(family,name,id,cell(x),cell(sx),cell(y),cell(sy),cell(p),cell(delta),cell(ratio(y,x)),
                        ok ? aboveThreshold(x,y) : "NA",p == null ? "NA" : p < .05,ok ? "OK" : "SKIP",
                        !ok ? "MISSING_ESTIMATE" : x == 0 ? "ZERO_DENOMINATOR" : "OK");
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply at least one pair");
        if (zero > 0) warnings.add("SKIPPED " + zero + " ratios with zero X. Differences still use those pairs.");
        if (reported > 0) warnings.add("REPORTED_P is carried through. Verify its original test, including covariance."
                + " The GAP_GT_0_1 and REPORTED_LT_0_05 flags are descriptive.");
        manifest.put("rows",seen.size());
        groups.write(dir,manifest,warnings);
    }

    private static void capture(Map<String,String> opts,Path path,Path dir,Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        if (!opts.containsKey("scores")) throw new VariantScoreAnalysis.Unavailable("Supply --scores with ID and R2");
        var scores = PhmTables.input(opts,"scores");
        if (Files.isSameFile(path,scores.path())) throw new IOException("Use separate estimate and score files");
        Map<String,Double> values = new LinkedHashMap<>();
        try (var table = PhmTables.open(scores.path(),"ID","R2")) {
            for (var row : table) {
                String id = label(row,"ID");
                Double r2 = value(row,"R2");
                if (r2 != null && (r2 < 0 || r2 > 1)) throw new IOException("R2 outside [0,1] for " + id);
                if (values.containsKey(id)) throw new IOException("Duplicate score ID " + id);
                values.put(id,r2);
            }
        }
        if (values.isEmpty()) throw new IOException("Supply at least one score");
        scores.check();
        Set<String> ids = new HashSet<>();
        int skipped = 0, included = 0, above = 0;
        try (var table = PhmTables.open(path,"ID","KIND","OBSERVED_H2","LIABILITY_H2");
             var out = VariantScoreAnalysis.output(dir,"capture.tsv",
                     "ID","KIND","H2","R2","FRACTION","Decision","Reason","ABOVE_ONE")) {
            for (var row : table) {
                String id = label(row,"ID"), kind = label(row,"KIND");
                if (!ids.add(id)) throw new IOException("Duplicate trait ID " + id);
                Double observed = value(row,"OBSERVED_H2"), liability = value(row,"LIABILITY_H2");
                Double h2 = switch (kind) {
                    case "binary" -> liability;
                    case "quantitative" -> observed;
                    default -> throw new IOException("Use binary or quantitative for " + id);
                };
                boolean matched = values.containsKey(id);
                Double r2 = values.remove(id);
                Double fraction = h2 != null && h2 > 0 ? ratio(r2,h2) : null;
                String reason = !matched ? "UNMATCHED_ID" : r2 == null ? "MISSING_R2"
                        : h2 == null ? "MISSING_H2" : h2 <= 0 ? "NONPOSITIVE_H2" : "OK";
                String decision = fraction == null ? "SKIP" : fraction > .5 ? "INCLUDE" : "EXCLUDE";
                if (fraction == null) skipped++;
                if (decision.equals("INCLUDE")) included++;
                if (fraction != null && fraction > 1) above++;
                out.printRecord(id,kind,cell(h2),cell(r2),cell(fraction),decision,reason,
                        fraction == null ? "NA" : fraction > 1);
            }
            if (ids.isEmpty()) throw new IOException("Supply at least one heritability estimate");
            for (var extra : values.entrySet()) {
                skipped++;
                out.printRecord(extra.getKey(),"NA","NA",cell(extra.getValue()),"NA","SKIP","SCORE_ONLY","NA");
            }
        }
        if (skipped > 0) warnings.add("SKIPPED " + skipped
                + " traits. Check exact IDs, missing measurements and nonpositive heritabilities in capture.tsv.");
        if (above > 0) warnings.add("REVIEW " + above
                + " ratios above one. Verify scales, phenotype definitions, sampling uncertainty and score validation.");
        warnings.add("Use PRS-only R2 and the study's matching heritability scale. Check comparability before"
                + " interpreting an empirical R2/h2 ratio. It is not a probability.");
        manifest.put("scores_sha256",scores.sha256());
        manifest.put("rows",ids.size()+values.size());
        manifest.put("skipped",skipped);
        manifest.put("above_one",above);
        manifest.put("included",included);
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        String profile = FollowupSupport.required(opts,"profile");
        if (!profile.equals("capture") && opts.containsKey("scores")) throw new IOException("Only capture uses --scores");
        if (!profile.equals("x-autosome") && opts.containsKey("complete"))
            throw new IOException("Only x-autosome uses --complete");
        var input = PhmTables.input(opts,"input");
        manifest.put("profile",profile);
        switch (profile) {
            case "paired" -> paired(input.path(),dir,manifest,warnings);
            case "capture" -> capture(opts,input.path(),dir,manifest,warnings);
            case "x-autosome" -> LdscAutosomes.run(input.path(),PhmTables.flag(opts,"complete",false),
                    dir,manifest,warnings);
            default -> throw new IOException("Choose --profile paired, capture or x-autosome");
        }
        input.check();
        manifest.put("input_sha256",input.sha256());
    }
}
