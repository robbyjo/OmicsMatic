/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.LdscConcordance.*;
import static org.jlinalg.cli.LdscCalibration.cell;
import static org.jlinalg.cli.LdscCalibration.checked;

/** R051 summary operations on disjoint female and male strata. */
final class LdscAutosomes {
    private LdscAutosomes() {}

    private static final String BASE = "COHORT TRAIT FX FX_SE FA FA_SE MX MX_SE MA MA_SE "
            + "F_LDSC F_LDSC_SE M_LDSC M_LDSC_SE";
    private static final String[] COLUMNS = BASE.split(" ");
    private static final List<String> TESTS = List.of("FX","MX","X","DIFF_X","DIFF_A");
    private static final String[] RESULT = (BASE+" X X_SE A A_SE F_XI F_XI_SE M_XI M_XI_SE XI XI_SE "
            + "DCR_X DCR_X_SE DCR_A DCR_A_SE DIFF_X DIFF_X_SE DIFF_A DIFF_A_SE "
            + "FX_P FX_FDR MX_P MX_FDR X_P X_FDR DIFF_X_P DIFF_X_FDR DIFF_A_P DIFF_A_FDR").split(" ");

    private static final class Trait {
        final String cohort, name;
        final Map<String,Double> data = new HashMap<>();
        int missingRatios;

        Trait(CSVRecord row) throws IOException {
            cohort = label(row,"COHORT");
            name = label(row,"TRAIT");
            for (int i=2;i<COLUMNS.length;i++) data.put(COLUMNS[i],value(row,COLUMNS[i]));
            for (String region : List.of("X","A")) {
                Double f = data.get("F"+region), m = data.get("M"+region);
                Double sf = data.get("F"+region+"_SE"), sm = data.get("M"+region+"_SE");
                if (f != null && m != null) {
                    data.put(region,checked(f/2+m/2,true));
                    data.put("DIFF_"+region,checked(m-f,true));
                    if (sf != null && sm != null) {
                        double se = checked(Math.hypot(sf,sm),false);
                        data.put(region+"_SE",checked(se/2,false));
                        data.put("DIFF_"+region+"_SE",se);
                    }
                }
            }
            computeRatio("F_XI","FX","FA");
            computeRatio("M_XI","MX","MA");
            computeRatio("XI","X","A");
            computeRatio("DCR_X","MX","FX");
            computeRatio("DCR_A","MA","FA");
            for (String test : TESTS) {
                Double estimate = data.get(test), se = data.get(test+"_SE");
                if (estimate != null && se != null) {
                    double z = checked(estimate/se,estimate == 0);
                    double p = 2*jdistlib.Normal.cumulative(-Math.abs(z),0,1,true,false);
                    data.put(test+"_P",checked(p,true));
                }
            }
        }

        private void computeRatio(String key,String numerator,String denominator) throws IOException {
            Double x = data.get(denominator), y = data.get(numerator);
            Double sx = data.get(denominator+"_SE"), sy = data.get(numerator+"_SE");
            Double r = ratio(y,x);
            if (r != null) {
                data.put(key,r);
                if (sx != null && sy != null)
                    data.put(key+"_SE",checked(Math.hypot(sy,r*sx)/Math.abs(x),false));
            }
            if (!data.containsKey(key+"_SE")) missingRatios++;
        }

        void write(VariantScoreAnalysis.TableWriter out) throws IOException {
            var fields = new Object[RESULT.length];
            fields[0] = cohort;
            fields[1] = name;
            for (int i=2;i<fields.length;i++) fields[i] = cell(data.get(RESULT[i]));
            out.printRecord(fields);
        }
    }

    private static boolean adjust(List<Trait> group,String test) {
        String column = test+"_P";
        if (group.stream().anyMatch(t -> !t.data.containsKey(column))) return false;
        var list = new ArrayList<>(group);
        list.sort(Comparator.comparingDouble(t -> t.data.get(column)));
        double q = 1;
        for (int i=list.size();i>=1;i--) {
            Trait t = list.get(i-1);
            q = Math.min(q,t.data.get(column)*list.size()/i);
            t.data.put(test+"_FDR",q);
        }
        return true;
    }

    static void run(Path input,boolean complete,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        var rows = new ArrayList<Trait>();
        var cohorts = new LinkedHashMap<String,List<Trait>>();
        var ids = new HashSet<List<String>>();
        var groups = new Groups();
        int unresolved = 0, unavailable = 0, negatives = 0;
        try (var table = PhmTables.open(input,COLUMNS)) {
            for (var row : table) {
                var trait = new Trait(row);
                String cohort = trait.cohort;
                if (!ids.add(List.of(cohort,trait.name)))
                    throw new IOException("Repeated trait in " + cohort + " for " + trait.name);
                rows.add(trait);
                cohorts.computeIfAbsent(cohort,k -> new ArrayList<>()).add(trait);
                unresolved += trait.missingRatios;
                var d = trait.data;
                for (String name : List.of("FX","MX","FA","MA","F_LDSC","M_LDSC"))
                    if (d.get(name) != null && d.get(name) < 0) negatives++;
                groups.add(cohort,"F_LDSC_GENESIS",d.get("F_LDSC"),d.get("FA"));
                groups.add(cohort,"M_LDSC_GENESIS",d.get("M_LDSC"),d.get("MA"));
                groups.add(cohort,"A_X",d.get("A"),d.get("X"));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply at least one cohort and trait");
        if (complete) {
            for (var family : cohorts.entrySet()) for (String test : TESTS)
                if (!adjust(family.getValue(),test)) {
                    unavailable++;
                    warnings.add("SKIPPED BH for " + family.getKey() + " " + test
                            + ". Restore every estimate and SE in that family.");
                }
        } else warnings.add("SKIPPED BH. Supply all traits for each cohort and declare --complete true.");
        if (unresolved > 0) warnings.add("REVIEW " + unresolved + " incomplete ratios or ratio SEs."
                + " Check for missing inputs and zero denominators in traits.tsv.");
        if (negatives > 0) warnings.add("REVIEW " + negatives + " negative estimates retained without truncation.");
        warnings.add("Confirm disjoint strata, consistent units and the zero sampling covariance assumptions."
                + " A small denominator can make a ratio unstable. Keep cohorts separate.");
        try (var out = VariantScoreAnalysis.output(dir,"traits.tsv",RESULT)) {
            for (var trait : rows) trait.write(out);
        }
        groups.write(dir,manifest,warnings);
        manifest.put("complete_declared",complete);
        manifest.put("cohorts",cohorts.size());
        manifest.put("rows",rows.size());
        manifest.put("bh_families",complete ? cohorts.size()*TESTS.size()-unavailable : 0);
        manifest.put("incomplete_ratios",unresolved);
    }
}
