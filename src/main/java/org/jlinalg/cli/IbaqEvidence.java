/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVPrinter;

import static org.jlinalg.cli.AnalysisFileSupport.input;

/** Reconstruct label-free quantities from the study's explicit measurement and peptide links. */
final class IbaqEvidence {
    private IbaqEvidence() {}

    private static final String TOTAL = "TOTAL";
    private static final Pattern ALLOWED = Pattern.compile(
            "(?:[1-9][0-9]* )?(?:Oxidation \\(M\\)|Acetyl \\(Protein N-term\\))");

    private static final class Group {
        final int id;
        final String key;
        final int count;
        final boolean eligible;
        final Map<String,TreeMap<Integer,Sum>> measurements = new HashMap<>();

        Group(MaxQuantTable row) throws IOException {
            id = row.id("id");
            key = row.token("Protein IDs");
            count = row.id("iBAQ peptides");
            eligible = !(flag(row,"Reverse") | flag(row,"Potential contaminant") | flag(row,"Only identified by site"));
            // Zero peptide counts on unflagged groups require an explicit missing-value policy.
        }

        private static boolean flag(MaxQuantTable row,String key) throws IOException {
            String value = row.get(key);
            row.require(value.isEmpty() || value.equals("+"), "Use a blank or + in "+key);
            return !value.isEmpty();
        }

        void add(String sample,int charge,double x) throws IOException {
            charges(sample).computeIfAbsent(charge,i -> new Sum()).add(x);
        }

        TreeMap<Integer,Sum> charges(String sample) {
            return measurements.computeIfAbsent(sample,i -> new TreeMap<>());
        }
    }

    private static final class Peptide {
        final Set<Integer> groups = new HashSet<>();
        Integer razor;
        boolean unique;
        boolean excluded;
    }

    private static final class Sum {
        double value;
        long n;
        void add(double x) throws IOException {
            value += x;
            if (!Double.isFinite(value)) throw new IOException("Intensity overflow. Check linear units");
            ++n;
        }
    }

    private static final class Links {
        final Map<Integer,Group> groups = new LinkedHashMap<>();
        final Map<Integer,Peptide> peptides = new HashMap<>();
        final Map<Integer,Set<Integer>> pending = new HashMap<>();
        final Map<Integer,Integer> peptideByEvidence = new HashMap<>();
        final SortedSet<String> experiments = new TreeSet<>();
        final Map<String,Long> outcomes = new TreeMap<>();
        int eligible;
        long rows;

        void groups(Path file,boolean allowMissing) throws IOException {
            var names = new HashSet<String>();
            try (var t = new MaxQuantTable(file)) {
                t.need("id","Protein IDs","iBAQ peptides","Peptide IDs","Peptide is razor","Evidence IDs",
                        "Reverse","Potential contaminant","Only identified by site");
                while (t.next()) {
                    var group = new Group(t);
                    t.require(!group.eligible || group.count>0 || allowMissing,
                            "Zero iBAQ peptides. Check the reference or use --zero-count missing to retain undefined values");
                    t.require(groups.put(group.id, group)==null && names.add(group.key), "Repeated group id or Protein IDs");
                    if (group.eligible) ++eligible;
                    int[] ids = t.ids("Peptide IDs");
                    String[] razor = t.token("Peptide is razor").split(";",-1);
                    t.require(ids.length==razor.length,"Align Peptide IDs and Peptide is razor");
                    for (int i=0;i<ids.length;i++) {
                        var p = peptides.computeIfAbsent(ids[i],k -> new Peptide());
                        p.groups.add(group.id);
                        if ("True".equals(razor[i])) {
                            t.require(p.razor==null,"Multiple razor groups for peptide "+ids[i]);
                            p.razor = group.id;
                        } else t.require("False".equals(razor[i]),"Expected True or False in Peptide is razor");
                    }
                    for (int e : t.ids("Evidence IDs")) pending.computeIfAbsent(e,k -> new HashSet<>()).add(group.id);
                }
            }
            if (eligible==0) throw new IOException("No eligible protein groups. Inspect group flags");
            for (var e : peptides.entrySet())
                if (e.getValue().razor==null) throw new IOException("Missing razor group for peptide "+e.getKey());
        }

        void unique(Path file) throws IOException {
            var seen = new HashSet<Integer>();
            try (var t = new MaxQuantTable(file)) {
                t.need("id","Protein group IDs","Unique (Groups)","Evidence IDs");
                while (t.next()) {
                    int id = t.id("id");
                    var p = peptides.get(id);
                    t.require(p!=null && seen.add(id),"Unknown or repeated peptide "+id);
                    t.require(same(p.groups,t.ids("Protein group IDs")),"Group links disagree for peptide "+id);
                    String u = t.get("Unique (Groups)");
                    t.require(u.equals("yes") || u.equals("no"),"Use yes or no in Unique (Groups)");
                    p.unique = u.equals("yes");
                    t.require(!p.unique || p.groups.size()==1,"A unique peptide must map to one group");
                    for (int e : t.ids("Evidence IDs"))
                        t.require(peptideByEvidence.put(e,id)==null,"Repeated peptide link to evidence "+e);
                }
                t.require(seen.size()==peptides.size(),"Missing peptides. Supply the matching complete export");
            }
        }

        private static boolean same(Set<Integer> expected,int[] ids) {
            // MaxQuantTable.ids has already rejected duplicate entries.
            if (expected==null || expected.size()!=ids.length) return false;
            for (int i : ids) if (!expected.contains(i)) return false;
            return true;
        }

        // Establish counterpart exclusions across the entire run, including unquantified features.
        void index(Path file,boolean validatePeptides,IbaqSettings settings) throws IOException {
            try (var t = new MaxQuantTable(file)) {
                t.need("id","Peptide ID","Protein group IDs","Charge","Intensity","Modifications","Experiment");
                while (t.next()) {
                    int id = t.id("id"), peptide = t.id("Peptide ID");
                    var p = peptides.get(peptide);
                    int[] groupsForRow = t.ids("Protein group IDs");
                    t.require(same(pending.remove(id),groupsForRow),"Duplicate, unknown or inconsistent evidence id "+id);
                    t.require(p!=null && same(p.groups,groupsForRow),"Inconsistent peptide assignment for evidence "+id);
                    if (validatePeptides) t.require(Objects.equals(peptideByEvidence.remove(id),peptide),
                            "Peptide evidence links disagree for evidence "+id);
                    String sample = t.token("Experiment");
                    t.require(!sample.equals(TOTAL) && !sample.equals("Protein IDs") && !sample.equals("protein_id"),
                            "Reserved experiment name "+sample);
                    if (settings!=null) settings.checkRun(t.token("Raw file"),sample);
                    experiments.add(sample);
                    String mods = t.token("Modifications");
                    if (!mods.equals("Unmodified")) {
                        for (String mod : mods.split(",",-1)) {
                            t.require(!mod.isBlank() && !mod.equals("Unmodified"),"Check Modifications");
                            if (!ALLOWED.matcher(mod.strip()).matches()) p.excluded = true;
                        }
                    }
                    ++rows;
                }
                t.require(rows>0 && pending.isEmpty() && peptideByEvidence.isEmpty(),
                        "Missing evidence. Supply all linked rows from the same export");
            }
        }

        void aggregate(Path file,boolean unique,Path dir) throws IOException {
            try (var t = new MaxQuantTable(file);
                 var ledger = report(dir,"measurements","evidence_id","peptide_id","sample","charge",
                         "intensity","assigned_group","decision")) {
                while (t.next()) {
                    int id = t.id("id"), peptide = t.id("Peptide ID");
                    var p = peptides.get(peptide);
                    String sample = t.token("Experiment");
                    int charge = t.id("Charge");
                    t.require(charge>0,"Charge must be positive");
                    String raw = t.get("Intensity");
                    double x = raw.isEmpty() ? 0 : t.number("Intensity");
                    var g = unique && !p.unique ? null : groups.get(p.razor);
                    String status;
                    if (g==null) status = "NON_UNIQUE";
                    else if (!g.eligible) status = "FLAGGED_GROUP";
                    else if (p.excluded) status = "EXCLUDED_PEPTIDE";
                    else if (raw.isEmpty()) status = "MISSING";
                    else if (x==0) status = "ZERO";
                    else {
                        g.add(sample,charge,x);
                        g.add(TOTAL,charge,x);
                        status = "INCLUDED_IN_CHARGE_SUM";
                    }
                    outcomes.merge(status,1L,Long::sum);
                    ledger.printRecord(id,peptide,sample,charge,raw,g==null ? "NA" : g.id,status);
                }
            }
        }
    }

    private static CSVPrinter report(Path dir,String name,String... header) throws IOException {
        var p = CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve(name+".tsv")));
        if (header.length>0) p.printRecord((Object[])header);
        return p;
    }

    private static boolean near(double a,double b) {
        return Math.abs(a-b)<=1e-4*Math.max(a,b);
    }

    static void calculate(Map<String,String> options,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        var settings = options.containsKey("mqpar") || options.containsKey("parameters")
                ? IbaqSettings.read(options,manifest,warnings) : null;
        String assignment = settings==null ? FollowupSupport.required(options,"assignment") : settings.assignment();
        String charge = settings==null ? FollowupSupport.required(options,"charge") : settings.charge();
        String zero = options.getOrDefault("zero-count","fail");
        if (!Set.of("fail","missing").contains(zero)) throw new IOException("Choose --zero-count fail or missing");
        manifest.put("zero_count_policy",zero);
        manifest.put("settings_source",settings==null ? "explicit" : "mqpar and parameters");
        boolean unique = assignment.equals("unique");
        boolean all = charge.equals("all");
        boolean compare = options.containsKey("compare");
        if (!unique && !assignment.equals("razor")) throw new IOException("Choose --assignment unique or razor");
        boolean validatePeptides = options.containsKey("peptides");
        if (unique && !validatePeptides) throw new IOException(
                "Use --peptides peptides.txt for unique assignment. Group counts cannot establish uniqueness");
        if (!all && !charge.equals("lowest-ge2") && !charge.equals("ge2-or-one"))
            throw new IOException("Choose --charge all, lowest-ge2 or ge2-or-one");
        if (compare && !"reported".equals(options.get("compare"))) throw new IOException("Use --compare reported");
        var groups = input(options,"proteins");
        var evidence = input(options,"input");
        var data = new Links();
        data.groups(groups.path(),zero.equals("missing"));
        if (validatePeptides) {
            var peptides = input(options,"peptides");
            data.unique(peptides.path());
            manifest.put("peptides_sha256",peptides.sha256());
            peptides.check();
        }
        data.index(evidence.path(),validatePeptides,settings);
        evidence.check();
        data.aggregate(evidence.path(),unique,dir);
        manifest.put("input_sha256",evidence.sha256());
        manifest.put("proteins_sha256",groups.sha256());
        manifest.put("assignment",assignment);
        manifest.put("charge_rule",charge);
        manifest.put("global_counterpart_exclusion",true);
        manifest.put("evidence_rows",data.rows);
        manifest.put("evidence_outcomes",data.outcomes);
        manifest.put("protein_groups",data.groups.size());
        manifest.put("eligible_groups",data.eligible);
        manifest.put("experiments",data.experiments);
        long excluded = data.peptides.values().stream().filter(p -> p.excluded).count();
        manifest.put("excluded_peptide_ids",excluded);
        if (excluded>0) warnings.add(excluded+" peptide IDs excluded across all experiments because at least one row had "+
                "a modification outside the permitted set. Check the study settings and measurements.tsv.");
        if (data.eligible<data.groups.size()) warnings.add((data.groups.size()-data.eligible)+
                " flagged groups omitted. Review groups.tsv. Their razor signals were not reassigned.");
        summarize(data,dir,all,charge.equals("ge2-or-one"),manifest,warnings);
        if (compare) compare(groups.path(),dir,manifest,warnings);
        if (!all) warnings.add("Charge selection is an empirical reconstruction. Verify the original study settings. "+
                "The TOTAL charge is chosen separately, so summing sample values may give a different result.");
        warnings.add("Use the original published values for study reanalysis. Check observable counts, "+
                "group assignments and measurement decisions. No licensed search was run.");
        evidence.check();
        groups.check();
        if (settings!=null) settings.check();
    }

    private static void summarize(Links data,Path dir,boolean all,boolean fallback,Map<String,Object> m,List<String> warnings)
            throws IOException {
        var names = new ArrayList<>(data.experiments);
        names.add(TOTAL);
        long absent = 0, single = 0, zeroCount = 0, chargeOne = 0;
        try (var groups = report(dir,"groups","group_id","Protein IDs","status");
             var detail = report(dir,"ibaq","group_id","sample","selected_charge","sum_intensity","numerator",
                     "observable_peptides","ibaq","status");
             var charges = report(dir,"charges","group_id","sample","charge","features","intensity","selected");
             var matrix = report(dir,"protein-groups")) {
            matrix.print("Protein IDs");
            matrix.printRecord(data.experiments);
            for (var g : data.groups.values()) {
                groups.printRecord(g.id,g.key,!g.eligible ? "FLAGGED" : g.count==0 ? "ZERO_COUNT" : "INCLUDED");
                if (!g.eligible) continue;
                matrix.print(g.key);
                for (String sample : names) {
                    var byCharge = g.charges(sample);
                    Integer lowest = byCharge.ceilingKey(2);
                    if (fallback && lowest==null && byCharge.containsKey(1)) {
                        lowest = 1;
                        ++chargeOne;
                    }
                    var sum = new Sum();
                    var selected = new Sum();
                    for (var e : byCharge.entrySet()) {
                        var bin = e.getValue();
                        boolean include = all || e.getKey().equals(lowest);
                        sum.add(bin.value);
                        if (include) selected.add(bin.value);
                        charges.printRecord(g.id,sample,e.getKey(),bin.n,bin.value,include);
                    }
                    String label = selected.n==0 ? "NA" : all ? "ALL" : String.valueOf(lowest);
                    if (g.count==0) {
                        ++zeroCount;
                        detail.printRecord(g.id,sample,label,sum.value,selected.value,0,"NA","ZERO_COUNT");
                        if (!sample.equals(TOTAL)) matrix.print("NA");
                        continue;
                    }
                    String status = "OK";
                    if (byCharge.isEmpty()) { ++absent; status = "NO_SIGNAL"; }
                    else if (selected.n==0) { ++single; status = "NO_ELIGIBLE_CHARGE"; }
                    double value = selected.value / g.count;
                    if (value==0 && selected.n>0) throw new IOException("Abundance underflow for group "+g.id);
                    detail.printRecord(g.id,sample,label,sum.value,selected.value,g.count,value,status);
                    if (!sample.equals(TOTAL)) matrix.print(selected.n==0 ? "NA" : Double.toString(value));
                }
                matrix.println();
            }
        }
        m.put("charge_one_fallback_cells",chargeOne);
        m.put("zero_count_cells",zeroCount);
        if (zeroCount>0) warnings.add("ZERO_COUNT in "+zeroCount+" cells including totals. The theoretical peptide "+
                "count is zero. Abundance is undefined (NA). Check the reference and keep reported values separate.");
        if (chargeOne>0) warnings.add("Used charge 1 alone in "+chargeOne+" cells including totals. "+
                "Review charges.tsv and compare the selected rule with the exported settings.");
        m.put("no_signal_cells",absent);
        m.put("no_eligible_charge_cells",single);
        if (absent+single>0) warnings.add("NO_SIGNAL in "+absent+" cells and NO_ELIGIBLE_CHARGE in "+single+
                " cells including totals. Review ibaq.tsv. These zeros denote unavailable signals. "+
                "They are NA in protein-groups.tsv.");
    }

    // Only this optional step reads the study estimates. They cannot affect assignment or reconstruction.
    private static void compare(Path file,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        long compared = 0, different = 0, original = 0, undefined = 0;
        try (var groups = new MaxQuantTable(file);
             var computed = new MaxQuantTable(dir.resolve("ibaq.tsv"));
             var report = report(dir,"comparison","group_id","sample","reported_intensity","sum_intensity",
                     "reported_ibaq","ibaq","intensity_agrees","ibaq_agrees","intensity_over_count_agrees")) {
            while (groups.next()) {
                var g = new Group(groups);
                if (!g.eligible) continue;
                String sample;
                do {
                    if (!computed.next() || computed.id("group_id")!=g.id) throw new IOException("Group order changed");
                    sample = computed.token("sample");
                    String suffix = sample.equals(TOTAL) ? "" : " "+sample;
                    double x = groups.number("Intensity"+suffix), intensity = computed.number("sum_intensity");
                    boolean matchI = near(x,intensity);
                    if (g.count==0) {
                        String raw = groups.get("iBAQ"+suffix);
                        boolean missing = raw.equals("NaN");
                        if (!missing) groups.number("iBAQ"+suffix); // Only a literal NaN or a finite measurement.
                        if (!matchI || !missing) ++different;
                        ++compared;
                        ++undefined;
                        report.printRecord(g.id,sample,x,intensity,raw,"NA",matchI,missing ? "NA" : "false","NA");
                        continue;
                    }
                    double y = groups.number("iBAQ"+suffix), value = computed.number("ibaq");
                    boolean matchB = near(y,value), naive = near(x/g.count,y);
                    if (!matchI || !matchB) ++different;
                    if (!naive) ++original;
                    ++compared;
                    report.printRecord(g.id,sample,x,intensity,y,value,matchI,matchB,naive);
                } while (!sample.equals(TOTAL));
            }
            if (computed.next()) throw new IOException("Incomplete comparison");
        }
        m.put("compared",compared);
        m.put("numeric_ibaq_comparisons",compared-undefined);
        m.put("undefined_ibaq_cells",undefined);
        m.put("discrepant_cells",different);
        m.put("reported_intensity_over_count_disagreements",original);
        if (different>0) warnings.add("DISCREPANCY in "+different+" of "+compared+
                " cells. See comparison.tsv. Check settings, group assignments and input precision. "+
                "Do not replace the published estimates.");
    }
}
