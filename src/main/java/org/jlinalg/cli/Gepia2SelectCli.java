/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;

/** Cohort-level feature selection as reported for the P040 cytokine families. */
final class Gepia2SelectCli {
    static final String HELP = """
            gepia2 select --correlations FILE --families FILE --target FEATURE --out NEW
              [--criterion highest-r|highest-absolute-r]
            Supply correlations.tsv from gepia2 correlate. The family table needs family and
            feature columns, one literal symbol or transcript per row. For each cohort and
            family, the default selects the greatest signed Pearson coefficient. Exact ties
            retain every winner. highest-absolute-r is a sensitivity option. The output
            reports all candidates and marks incomplete families. P values are the original
            pairwise values; choosing the highest correlation affects their interpretation.
            """;
    private static final Set<String> OPTIONS = Set.of("correlations","families","target","out","criterion");
    private record Fit(double r, String rawR, String p, String logP, String n, String status) {
        boolean defined() { return status.equals("ok"); }
    }
    private Gepia2SelectCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), OPTIONS);
            return VariantScoreAnalysis.execute("gepia2","select",options,out,err,
                    (dir,manifest,warnings) -> analyze(options,dir,manifest,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gepia2 select --help.");
            return 2;
        }
    }

    private static String id(String value) throws IOException {
        if (value.isBlank() || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Blank or control character in cohort, family or feature name");
        return value;
    }

    private static Map<String,LinkedHashSet<String>> families(Path path, String target) throws IOException {
        var definitions = new LinkedHashMap<String,LinkedHashSet<String>>();
        try (var table = IntogenTables.open(path,List.of("family","feature"))) {
            for (CSVRecord row : table) {
                String family = id(row.get("family")), feature = id(row.get("feature"));
                if (feature.equals(target)) throw new IOException("Target also occurs in family " + family);
                if (!definitions.computeIfAbsent(family,k -> new LinkedHashSet<>()).add(feature))
                    throw new IOException("Duplicate family member " + family + ", " + feature);
            }
        }
        if (definitions.isEmpty()) throw new IOException("Empty candidate family table");
        return definitions;
    }

    private static Map<String,Map<String,Fit>> fits(Path path, String target) throws IOException {
        var result = new LinkedHashMap<String,Map<String,Fit>>();
        try (var table = IntogenTables.open(path,List.of("cohort","x","y","n","r","p_two_sided","log10_p","status"))) {
            for (CSVRecord row : table) {
                String cohort = id(row.get("cohort")), x = id(row.get("x")), y = id(row.get("y"));
                if (!x.equals(target) && !y.equals(target)) continue;
                String feature = x.equals(target) ? y : x;
                String status = id(row.get("status"));
                String raw = row.get("r");
                double r = IntogenTables.numeric(raw);
                if (status.equals("ok") && (!Double.isFinite(r) || Math.abs(r)>1))
                    throw new IOException("Invalid Pearson r for " + cohort + ", " + feature);
                double p = IntogenTables.numeric(row.get("p_two_sided"));
                double log = IntogenTables.numeric(row.get("log10_p"));
                if ((!Double.isNaN(p) && (p<0 || p>1)) || log>0)
                    throw new IOException("Invalid P value for " + cohort + ", " + feature);
                Fit fit = new Fit(r,raw,row.get("p_two_sided"),row.get("log10_p"),row.get("n"),status);
                if (result.computeIfAbsent(cohort,k -> new LinkedHashMap<>()).putIfAbsent(feature,fit)!=null)
                    throw new IOException("Duplicate pair for " + cohort + ", " + feature);
            }
        }
        if (result.isEmpty()) throw new VariantScoreAnalysis.Unavailable("No correlation rows for the supplied target " + target);
        return result;
    }

    private static void analyze(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        String target = id(FollowupSupport.required(options,"target"));
        String criterion = options.getOrDefault("criterion","highest-r");
        if (!Set.of("highest-r","highest-absolute-r").contains(criterion)) throw new IOException("Unknown --criterion " + criterion);
        Path source = Path.of(FollowupSupport.required(options,"correlations"));
        Path members = Path.of(FollowupSupport.required(options,"families"));
        var definitions = families(members,target);
        var byCohort = fits(source,target);
        manifest.put("correlations_sha256",FollowupSupport.hash(source));
        manifest.put("families_sha256",FollowupSupport.hash(members));
        manifest.put("criterion",criterion);
        int incomplete = 0;
        try (var winners = VariantScoreAnalysis.output(dir,"selected.tsv","cohort","family","target","feature","n","r","p_two_sided","log10_p","candidate_coverage","tied_winners");
             var candidates = VariantScoreAnalysis.output(dir,"candidates.tsv","cohort","family","target","feature","n","r","p_two_sided","log10_p","status","selected");
             var counts = VariantScoreAnalysis.output(dir,"families.tsv","cohort","family","candidate_features","defined","absent","undefined","winners","coverage")) {
            for (var cohort : byCohort.entrySet()) {
                for (var family : definitions.entrySet()) {
                    double best = Double.NEGATIVE_INFINITY;
                    int good = 0, absent = 0;
                    var chosen = new LinkedHashSet<String>();
                    for (String name : family.getValue()) {
                        Fit f = cohort.getValue().get(name);
                        if (f==null) { absent++; continue; }
                        if (!f.defined()) continue;
                        good++;
                        double score = criterion.equals("highest-r") ? f.r() : Math.abs(f.r());
                        if (score>best) { chosen.clear(); best=score; }
                        if (score==best) chosen.add(name);
                    }
                    int total = family.getValue().size();
                    String coverage = good==total ? "complete" : good==0 ? "unavailable" : "partial";
                    if (good!=total) incomplete++;
                    counts.printRecord(cohort.getKey(),family.getKey(),total,good,absent,total-good-absent,chosen.size(),coverage);
                    for (String name : family.getValue()) {
                        Fit f = cohort.getValue().get(name);
                        if (f==null) f = new Fit(Double.NaN,"NA","NA","NA","NA","absent-from-report");
                        boolean selected = chosen.contains(name);
                        candidates.printRecord(cohort.getKey(),family.getKey(),target,name,f.n(),f.rawR(),f.p(),f.logP(),f.status(),selected);
                        if (selected) winners.printRecord(cohort.getKey(),family.getKey(),target,name,f.n(),f.rawR(),f.p(),f.logP(),coverage,chosen.size());
                    }
                }
            }
        }
        if (incomplete>0) warnings.add(incomplete + " cohort/family combinations have absent or undefined coefficients. "
                + "Check families.tsv and candidates.tsv before interpreting a selected feature.");
        manifest.put("families",definitions.size());
        manifest.put("cohorts",byCohort.size());
        manifest.put("incomplete_cohort_families",incomplete);
    }
}
