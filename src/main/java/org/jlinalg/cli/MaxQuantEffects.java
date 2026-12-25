/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Compare deposited and reconstructed TMT10 quantification with the same three-condition design. */
final class MaxQuantEffects {
    private MaxQuantEffects() {}
    private static final String[] FLAGS = {"Reverse", "Potential contaminant", "Only identified by site"};
    private static final String UNIQUE = "Unique peptides", RAZOR = "Razor + unique peptides", SELECTED = "Selected peptides";
    private static final String[] CHANNELS = Arrays.copyOfRange(MaxQuantRollup.NAMES, 10, 20);
    private static final int[][] TWO = {{0,1,2},{3,4,5}};
    private static final int[][] THREE = {{0,1,2},{3,4,5},{6,7,8}};

    private record Identity(String proteins, int flags, int unique, int assigned) {
        boolean eligible() { return flags == 0 && unique > 0; }
    }
    private record Group(Identity identity, double[] values) {
        boolean full() {
            if (!identity.eligible()) return false;
            for (double v : values) if (v == 0) return false;
            return true;
        }
        boolean completeGroup(int[] channels) {
            if (!identity.eligible()) return false;
            for (int[] group : THREE) {
                boolean complete = true;
                for (int j : group) if (values[channels[j]] == 0) complete = false;
                if (complete) return true;
            }
            return false;
        }
    }
    private record Design(int[] channels, String[] names) {
        static Design read(Path path) throws IOException {
            var design = new LinkedHashMap<String,List<Integer>>();
            var seen = new HashSet<Integer>();
            try (var t = new MaxQuantTable(path)) {
                t.need("channel","group");
                while (t.next()) {
                    int channel = t.id("channel");
                    t.require(channel > 0 && channel <= 10 && seen.add(channel), "Use distinct channels from 1 to 10");
                    design.computeIfAbsent(t.token("group"), key -> new ArrayList<>()).add(channel - 1);
                }
            }
            if (design.size() != 3 || design.values().stream().anyMatch(v -> v.size() != 3))
                throw new IOException("Give three groups of three channels each, omitting the pool");
            return new Design(design.values().stream().flatMap(List::stream).mapToInt(Integer::intValue).toArray(),
                    design.keySet().toArray(String[]::new));
        }
    }

    private record Profile(String name, String policy, Map<Integer,Group> groups) {
        static Profile read(String name, String policy, Path path, Profile baseline) throws IOException {
            var groups = new LinkedHashMap<Integer,Group>();
            try (var t = new MaxQuantTable(path)) {
                t.need("id","Protein IDs",UNIQUE,RAZOR);
                t.need(FLAGS);
                t.need(CHANNELS);
                if (baseline != null) t.need(SELECTED);
                while (t.next()) {
                    int id = t.id("id");
                    int flags = 0;
                    for (String column : FLAGS) {
                        String value = t.get(column);
                        t.require(value.isEmpty() || value.equals("+"), "Invalid " + column);
                        flags = flags * 2 + (value.isEmpty() ? 0 : 1);
                    }
                    var key = new Identity(t.token("Protein IDs"), flags, t.id(UNIQUE), t.id(RAZOR));
                    t.require(key.assigned >= key.unique, "Razor count below unique count");
                    if (baseline != null) {
                        var expected = baseline.groups.get(id);
                        t.require(expected != null && key.equals(expected.identity),
                                "Group identity, flags or peptide counts differ for id " + id);
                        t.require(t.id(SELECTED) == (policy.equals("unique") ? key.unique : key.assigned),
                                "Selected peptide count disagrees with " + policy + " for id " + id);
                    }
                    t.require(groups.putIfAbsent(id, new Group(key, t.numbers(CHANNELS))) == null,
                            "Duplicate protein group id " + id);
                }
            }
            if (groups.isEmpty() || baseline != null && groups.size() != baseline.groups.size())
                throw new IOException("Supply every group, including filtered rows, in " + name);
            return new Profile(name, policy, groups);
        }
    }

    private static List<Profile> profiles(Map<String,Path> files, Map<String,String> hashes) throws IOException {
        var baseline = Profile.read("published","export",files.get("groups"),null);
        var input = files.get("profiles").toAbsolutePath();
        var profiles = new ArrayList<>(List.of(baseline));
        var names = new HashSet<>(Set.of(baseline.name));
        try (var t = new MaxQuantTable(input)) {
            t.need("profile","policy","file");
            while (t.next()) {
                String name = t.token("profile"), policy = t.token("policy");
                t.require(names.add(name) && !name.contains("/"), "Duplicate, invalid or reserved profile " + name);
                t.require(policy.equals("unique") || policy.equals("razor"), "Use policy unique or razor");
                var path = input.resolveSibling(t.token("file")).normalize();
                if (!Files.isRegularFile(path) || !Files.isReadable(path))
                    throw new NoSuchFileException("Supply readable profile " + name + " at " + path);
                String before = hash(path);
                profiles.add(Profile.read(name, policy, path, baseline));
                hashes.put("profile/" + name, before);
                if (!before.equals(hash(path))) throw new IOException("Profile changed while reading " + name);
            }
        }
        if (profiles.size() == 1) throw new IOException("Supply at least one reconstructed profile");
        return profiles;
    }

    private record Settings(PerseusBalanced two, PerseusBalanced three) {}
    private record Result(double difference, double tp, double tq, boolean t, double ap, double aq, boolean a) {}
    private record Fit(double[] medians, Map<Integer,Result> results, int zeroT, int zeroA) {}

    private static double[] center(Profile profile, List<Integer> ids, Design design, double[][] data) {
        int n = ids.size();
        double[] column = new double[n], medians = new double[design.channels.length];
        for (int j = 0; j < medians.length; j++) {
            for (int i = 0; i < n; i++) {
                double v = profile.groups.get(ids.get(i)).values[design.channels[j]];
                column[i] = data[i][j] = Math.log(v) / Math.log(2);
            }
            Arrays.sort(column);
            medians[j] = 0.5 * (column[(n-1)/2] + column[n/2]);
            for (double[] row : data) row[j] -= medians[j];
        }
        return medians;
    }

    static Map<Integer,double[]> completeReporters(Path input, Map<String,Long> totals) throws IOException {
        var profile = Profile.read("published", "export", input, null);
        Map<Integer,double[]> selected = new LinkedHashMap<>();
        long eligible = 0;
        for (var e : profile.groups.entrySet()) {
            if (e.getValue().identity.eligible()) eligible++;
            if (e.getValue().full()) selected.put(e.getKey(), e.getValue().values);
        }
        totals.put("export_rows", (long) profile.groups.size());
        totals.put("eligible", eligible);
        totals.put("complete", (long) selected.size());
        return selected;
    }

    /** P144 Figure 3r sensitivity panel. Keep eligibility independent of the six channels tested. */
    static Map<Integer,PerseusStatistics.Test> figure(Path groups, Map<String,Object> manifest,
                                                      Map<String,Long> totals) throws IOException {
        var profile = Profile.read("published", "export", groups, null);
        var ids = new ArrayList<Integer>();
        long eligible = 0;
        for (var entry : profile.groups.entrySet()) {
            if (entry.getValue().identity.eligible()) eligible++;
            if (entry.getValue().full()) ids.add(entry.getKey());
        }
        totals.put("export_rows", (long) profile.groups.size());
        totals.put("eligible", eligible);
        totals.put("complete", (long) ids.size());
        var tests = new LinkedHashMap<Integer,PerseusStatistics.Test>();
        if (ids.isEmpty()) return tests;
        var design = new Design(new int[]{2,4,6,1,3,5}, new String[]{"group33","control"});
        double[][] data = new double[ids.size()][6];
        manifest.put("channels", Arrays.stream(design.channels).map(i -> i+1).boxed().toList());
        manifest.put("log2_medians", Arrays.stream(center(profile, ids, design, data)).boxed().toList());
        for (int i = 0; i < ids.size(); i++)
            tests.put(ids.get(i), PerseusStatistics.two(data[i], TWO[0], TWO[1], false, 0));
        return tests;
    }

    private static Fit fit(Profile profile, List<Integer> ids, Design design, Settings settings) {
        int n = ids.size();
        if (n == 0) return new Fit(new double[0], Map.of(), 0, 0);
        double[][] data = new double[n][9];
        double[] medians = center(profile, ids, design, data);
        var two = PerseusStatistics.permutation(data, TWO, false, 0, settings.two);
        var three = PerseusStatistics.permutation(data, THREE, true, 0, settings.three);
        var results = new LinkedHashMap<Integer,Result>();
        int zeroT = 0, zeroA = 0;
        for (int i = 0; i < n; i++) {
            var t = two.tests()[i];
            var a = three.tests()[i];
            if (t.se() == 0) zeroT++;
            if (a.se() == 0) zeroA++;
            results.put(ids.get(i), new Result(t.difference(), t.p(), two.q()[i], two.selected()[i],
                    a.p(), three.q()[i], three.selected()[i]));
        }
        return new Fit(medians, results, zeroT, zeroA);
    }

    private static void report(String panel, Profile profile, Fit fit, Design design, Writer values,
                               Writer medians, Map<String,Long> totals) throws IOException {
        for (int i = 0; i < fit.medians.length; i++)
            medians.write(panel+"\t"+profile.name+"\t"+(1+design.channels[i])+"\t"+design.names[i/3]
                    +"\t"+fit.medians[i]+"\n");
        long t = 0, a = 0;
        for (var item : fit.results.entrySet()) {
            var r = item.getValue();
            if (r.t) t++;
            if (r.a) a++;
            values.write(panel+"\t"+profile.name+"\t"+item.getKey()+"\t"
                    +profile.groups.get(item.getKey()).identity.proteins+"\t"+r.difference+"\t"+r.tp+"\t"
                    +r.tq+"\t"+r.t+"\t"+r.ap+"\t"+r.aq+"\t"+r.a+"\n");
        }
        String prefix = panel+"/"+profile.name+"/";
        totals.put(prefix+"tested", (long)fit.results.size());
        totals.put(prefix+"t_pass", t);
        totals.put(prefix+"anova_pass", a);
        totals.put(prefix+"zero_variance_t", (long)fit.zeroT);
        totals.put(prefix+"zero_variance_anova", (long)fit.zeroA);
    }

    private static void compare(String panel, Profile profile, Fit baseline, Fit fit, Writer out,
                                Map<String,Long> totals) throws IOException {
        long lost = 0, gained = 0, paired = 0, tLost = 0, tGained = 0, aLost = 0, aGained = 0;
        for (var id : profile.groups.keySet()) {
            Result before = baseline.results.get(id), after = fit.results.get(id);
            if (before == null && after == null) continue;
            out.write(panel+"\t"+profile.name+"\t"+id+"\t");
            if (before == null || after == null) {
                if (before == null) gained++; else lost++;
                out.write((before == null ? "added" : "removed")+"\tNA\tNA\tNA\tNA\tNA\n");
            } else {
                paired++;
                if (before.t != after.t) { if (after.t) tGained++; else tLost++; }
                if (before.a != after.a) { if (after.a) aGained++; else aLost++; }
                out.write("paired\t"+(after.difference-before.difference)+"\t"+before.t+"\t"+after.t
                        +"\t"+before.a+"\t"+after.a+"\n");
            }
        }
        String prefix = panel+"/"+profile.name+"/";
        totals.put(prefix+"added", gained);
        totals.put(prefix+"removed", lost);
        totals.put(prefix+"paired", paired);
        totals.put(prefix+"paired_t_lost", tLost);
        totals.put(prefix+"paired_t_gained", tGained);
        totals.put(prefix+"paired_anova_lost", aLost);
        totals.put(prefix+"paired_anova_gained", aGained);
    }

    static void analyze(Map<String,String> options, Map<String,Path> files, Map<String,String> hashes,
                        Path output, Map<String,Long> totals, List<String> warnings,
                        Map<String,Object> manifest) throws IOException {
        Settings settings;
        if ("all".equals(options.get("permutations"))) {
            if (options.containsKey("t-seed") || options.containsKey("anova-seed"))
                throw new IOException("Omit --t-seed and --anova-seed with --permutations all");
            settings = new Settings(PerseusBalanced.all(TWO), PerseusBalanced.all(THREE));
            manifest.put("randomization","balanced_exhaustive");
            manifest.put("t_permutations",settings.two.repetitions());
            manifest.put("anova_permutations",settings.three.repetitions());
        } else {
            int count = integer(options,"permutations",250,1,100000);
            settings = new Settings(
                    PerseusBalanced.sampled(count, integer(options,"t-seed",7,0,Integer.MAX_VALUE)),
                    PerseusBalanced.sampled(count, integer(options,"anova-seed",0,0,Integer.MAX_VALUE-100000)));
            manifest.put("permutations",count);
            manifest.put("t_seed",settings.two.seed());
            manifest.put("anova_seed",settings.three.seed());
        }
        Design design = Design.read(files.get("design"));
        var profiles = profiles(files, hashes);
        var policies = new LinkedHashMap<String,String>();
        for (Profile p : profiles) policies.put(p.name,p.policy);
        manifest.put("profiles",policies);
        manifest.put("groups_in_order",Arrays.asList(design.names));
        manifest.put("s0",0);
        manifest.put("fdr_limit",0.05);
        manifest.put("transform","log2 column median centered within each panel and profile");
        var order = profiles.get(0).groups.keySet();
        var common = order.stream().filter(id -> profiles.stream().allMatch(p -> p.groups.get(id).full())).toList();
        long tested = 0;
        try (var eligibility = Files.newBufferedWriter(output.resolve("eligibility.tsv"));
             var medians = Files.newBufferedWriter(output.resolve("medians.tsv"));
             var values = Files.newBufferedWriter(output.resolve("selections.tsv"));
             var comparison = Files.newBufferedWriter(output.resolve("comparison.tsv"))) {
            eligibility.write("profile\tid\teligible\tcomplete_group\tcomplete_panel\n");
            medians.write("panel\tprofile\tchannel\tgroup\tmedian_log2\n");
            values.write("panel\tprofile\tid\tprotein_ids\tdifference\tt_p\tt_q\tt_pass\tanova_p\tanova_q\tanova_pass\n");
            comparison.write("panel\tprofile\tid\tmembership\tdifference_change\tpublished_t\tprofile_t\tpublished_anova\tprofile_anova\n");
            Fit baseline = null, matched = null;
            for (Profile p : profiles) {
                var ids = new ArrayList<Integer>();
                long clean = 0, one = 0;
                for (int id : order) {
                    Group g = p.groups.get(id);
                    boolean eligible = g.identity.eligible(), complete = g.completeGroup(design.channels);
                    if (eligible) clean++;
                    if (complete) one++;
                    if (g.full()) ids.add(id);
                    eligibility.write(p.name+"\t"+id+"\t"+eligible+"\t"+complete+"\t"+g.full()+"\n");
                }
                totals.put(p.name+"/eligible",clean);
                totals.put(p.name+"/complete_group",one);
                tested += ids.size();
                Fit own = fit(p, ids, design, settings);
                Fit shared = common.equals(ids) ? own : fit(p, common, design, settings);
                report("own",p,own,design,values,medians,totals);
                report("common",p,shared,design,values,medians,totals);
                if (baseline == null) {
                    baseline = own;
                    matched = shared;
                } else {
                    compare("own",p,baseline,own,comparison,totals);
                    compare("common",p,matched,shared,comparison,totals);
                }
                if (ids.isEmpty()) warnings.add("No complete ten-channel groups in "+p.name+". Review eligibility.tsv.");
                if (own.zeroT + own.zeroA + shared.zeroT + shared.zeroA > 0)
                    warnings.add("Zero within-group variance in "+p.name+". These tests use P=1. See summary.tsv.");
            }
        }
        totals.put("tested_profile_rows",tested);
        totals.put("common_groups",(long)common.size());
        if (common.isEmpty()) warnings.add("No groups shared by every complete panel. No common-panel comparison.");
        warnings.add("Tests use all ten channels for completeness, including the pool. See eligibility.tsv for the "
                +"wider one-condition rule. Median centering and the permutation method are analysis choices.");
        warnings.add("Use common rows for matched comparisons. Read added and removed separately from changed decisions.");
    }
}
