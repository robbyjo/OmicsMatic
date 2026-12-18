/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.FusionReportInputs.Entry;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R006 retrospective concordance on supplied reports. */
final class FusionReportsCli {
    private FusionReportsCli() {}

    private static final String HELP = """
            fusion-reports published --input lists.tsv --out NEW
              Count caller evidence, co-occurrence and sensitivity to removing one caller.
              Columns event, tools. Leave event empty only for a continuation of the prior group.
              Use one comma-separated list per physical row. Supply unique anonymous event IDs.
            fusion-reports combine --input reports.tsv [--aliases names.tsv] --out NEW
              One sample per run. Columns caller, file. Paths resolve beside reports.tsv.
              Supply one result file per caller. Optional exact mapping columns alias, symbol.
              Rank within caller before counting distinct callers by unordered partner pair.
            Recognized names: Arriba, CICERO, FusionMap, FusionCatcher, JAFFA, MapSplice, STAR-Fusion.
            Counts cannot establish clinical significance, final selection or patient identity.
            SKIP3 missing files. FAIL2 invalid input. Read WARNINGS.md and retry in a new directory.
            See docs/literature/fusion-reports.md for version limits and assumptions.
            """;
    private static final List<String> CALLERS = List.of("Arriba","CICERO","FusionCatcher",
            "FusionMap","JAFFA","MapSplice","STAR-Fusion");
    private static final int MIN_TOOLS = 3;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean combine = op.equals("combine");
            if (!combine && !op.equals("published")) throw new IllegalArgumentException("Choose published or combine");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    combine ? Set.of("input","aliases","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("fusion-reports",op,opts,out,err,(dir,m,w) -> {
                var source = input(opts,"input");
                m.put("input_sha256",source.sha256());
                m.put("study","R006");
                m.put("minimum_callers",MIN_TOOLS);
                if (combine) combine(source.path(),dir,opts,m,w);
                else published(source.path(),dir,m,w);
                source.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See fusion-reports --help.");
            return 2;
        }
    }

    private static String text(String s, String name, CSVRecord r) throws IOException {
        if (s.isBlank() || s.chars().anyMatch(Character::isISOControl)) {
            throw new IOException("Supply a nonempty " + name + " without control characters at row " + r.getRecordNumber());
        }
        return s;
    }

    private static String caller(String raw, CSVRecord r) throws IOException {
        String canonical = StudyStatsEnFusion.canonicalCaller(raw.strip());
        if (canonical == null) throw new IOException("Check caller '" + raw + "' at row " + r.getRecordNumber());
        return canonical;
    }

    private static final class Block {
        final Map<String,Integer> mentions = new TreeMap<>();
        int lines, observations;
        void add(String raw, CSVRecord r) throws IOException {
            String list = raw.strip();
            if (list.endsWith(",")) list = list.substring(0,list.length()-1);
            for (String token : list.split(",",-1)) {
                mentions.merge(caller(token,r),1,Integer::sum);
                observations++;
            }
            lines++;
        }
    }

    private static void published(Path file, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        var blocks = new LinkedHashMap<String,Block>();
        Block current = null;
        int lists = 0;
        try (var t = open(file,"event","tools")) {
            for (var row : t) {
                String tools = field(row,"tools");
                String event = row.get("event");
                if (!event.isBlank()) {
                    current = new Block();
                    if (blocks.putIfAbsent(text(event,"event",row),current) != null) {
                        throw new IOException("Duplicate event at row " + row.getRecordNumber()
                                + ". Leave the ID empty for a continuation");
                    }
                }
                if (current == null) throw new IOException("A continuation must follow a named event");
                current.add(tools,row);
                lists++;
            }
        }
        if (blocks.isEmpty()) throw new IOException("Supply at least one caller list");
        manifest.put("physical_lists",lists);
        manifest.put("groups",blocks.size());
        int duplicates = 0, passed = 0;
        var counts = new HashMap<String,Integer>();
        var sole = new HashMap<String,Integer>();
        var lost = new HashMap<String,Integer>();
        int[][] pairs = new int[CALLERS.size()][CALLERS.size()];
        try (var events = output(dir,"events.tsv","event","lines","observations","callers","at_least_three");
             var members = output(dir,"members.tsv","event","caller","mentions")) {
            for (var entry : blocks.entrySet()) {
                Block b = entry.getValue();
                int n = b.mentions.size();
                duplicates += b.observations-n;
                if (n >= MIN_TOOLS) passed++;
                events.printRecord(entry.getKey(),b.lines,b.observations,n,n >= MIN_TOOLS);
                for (var observation : b.mentions.entrySet()) {
                    String name = observation.getKey();
                    members.printRecord(entry.getKey(),name,observation.getValue());
                    counts.merge(name,1,Integer::sum);
                    if (n == 1) sole.merge(name,1,Integer::sum);
                    if (n == MIN_TOOLS) lost.merge(name,1,Integer::sum);
                    int i = CALLERS.indexOf(name);
                    for (int j = i+1; j < CALLERS.size(); j++) {
                        if (b.mentions.containsKey(CALLERS.get(j))) pairs[i][j]++;
                    }
                }
            }
        }
        try (var report = output(dir,"callers.tsv","caller","events","sole","at_three_lost","at_least_three_without");
             var matrix = output(dir,"pairs.tsv","first","second","both","either")) {
            for (int i = 0; i < CALLERS.size(); i++) {
                String a = CALLERS.get(i);
                int total = counts.getOrDefault(a,0);
                int drop = lost.getOrDefault(a,0);
                report.printRecord(a,total,sole.getOrDefault(a,0),drop,passed-drop);
                for (int j = i+1; j < CALLERS.size(); j++) {
                    String b = CALLERS.get(j);
                    matrix.printRecord(a,b,pairs[i][j],total + counts.getOrDefault(b,0) - pairs[i][j]);
                }
            }
        }
        manifest.put("at_least_three",passed);
        if (duplicates > 0) warnings.add("WARNING. Counted " + duplicates
                + " repeated mentions only once per caller and event. Review members.tsv.");
        warnings.add("WARNING. Check that continuation rows belong to the preceding group. "
                + "A displayed group does not identify a unique patient. Caller lists alone "
                + "cannot establish support, background frequency or final retention.");
    }

    private static Map<String,String> aliases(Map<String,String> opts, Map<String,Object> m) throws IOException {
        if (!opts.containsKey("aliases")) return Map.of();
        var pin = input(opts,"aliases");
        Map<String,String> names = new HashMap<>();
        try (var t = open(pin.path(),"alias","symbol")) {
            for (var row : t) {
                String a = text(field(row,"alias"),"alias",row);
                String b = FusionReportInputs.symbol(text(field(row,"symbol"),"symbol",row));
                if (names.putIfAbsent(a,b) != null) throw new IOException("Supply one mapping per alias");
            }
        }
        if (names.isEmpty()) throw new IOException("Supply at least one alias or omit --aliases");
        for (String dest : names.values()) {
            if (!names.getOrDefault(dest,dest).equals(dest)) throw new IOException("Resolve chained or cyclic aliases first");
        }
        pin.check();
        m.put("aliases_sha256",pin.sha256());
        return names;
    }

    private record Pair(String first, String second) {
        static Pair of(Entry e, Map<String,String> names) {
            String a = names.getOrDefault(e.first(),e.first());
            String b = names.getOrDefault(e.second(),e.second());
            return a.compareTo(b) <= 0 ? new Pair(a,b) : new Pair(b,a);
        }
    }

    private record Vote(String caller, Entry entry, int rank, int total) {}
    private record Consensus(Pair pair, List<Vote> votes) {
        int count() { return votes.size(); }
        double mean() { return votes.stream().mapToInt(Vote::rank).average().orElseThrow(); }
    }

    private static void combine(Path file, Path dir, Map<String,String> opts,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        Map<String,String> names = aliases(opts,manifest);
        var inputs = new LinkedHashMap<String,Pin>();
        var hashes = new LinkedHashMap<String,String>();
        try (var t = open(file,"caller","file")) {
            for (var row : t) {
                String name = caller(field(row,"caller"),row);
                if (inputs.containsKey(name)) throw new IOException("Supply only one file for " + name);
                Path path = file.resolveSibling(text(field(row,"file"),"file",row)).normalize();
                var pin = Pin.read(path);
                for (Pin p : inputs.values()) {
                    if (Files.isSameFile(p.path(),path)) throw new IOException("One report cannot represent two callers");
                }
                inputs.put(name,pin);
                hashes.put(name,pin.sha256());
            }
        }
        if (inputs.isEmpty()) throw new IOException("Supply at least one caller report");
        manifest.put("report_sha256",hashes);
        manifest.put("reference_release","EnFusion 1.0.0");
        var all = new HashMap<Pair,List<Vote>>();
        try (var ranks = output(dir,"ranks.tsv","caller","row","first","second","support","rank","total","retained")) {
            for (var item : inputs.entrySet()) {
                String name = item.getKey();
                var rows = new ArrayList<>(FusionReportInputs.read(name,item.getValue().path()));
                if (rows.isEmpty()) warnings.add("WARNING. " + name + " supplied no observations. Check report completeness.");
                // Rank the complete report first, including later repeats. Java's list sort is stable.
                if (!name.equals("JAFFA") && !name.equals("STAR-Fusion")) {
                    rows.sort(Comparator.comparingLong(Entry::support).reversed());
                }
                Set<Pair> seen = new HashSet<>();
                int rank = 0, unresolved = 0;
                for (Entry e : rows) {
                    rank++;
                    boolean missing = name.equals("CICERO") && (e.first().equals("NA") || e.second().equals("NA"));
                    if (missing) unresolved++;
                    Pair pair = missing ? null : Pair.of(e,names);
                    boolean keep = !missing && seen.add(pair);
                    ranks.printRecord(name,e.row(),e.first(),e.second(),e.support(),rank,rows.size(),keep);
                    if (keep) all.computeIfAbsent(pair,k -> new ArrayList<>()).add(new Vote(name,e,rank,rows.size()));
                }
                if (unresolved>0) warnings.add("WARNING. "+unresolved+" CICERO rows with unresolved partners "
                        +"retain their ranks but do not vote. Supply curated symbols before comparing these pairs.");
            }
        }
        for (var pin : inputs.values()) pin.check();
        writeConsensus(dir,all);
        manifest.put("distinct_pairs",all.size());
        if (inputs.size() < CALLERS.size()) {
            var omitted = new ArrayList<>(CALLERS);
            omitted.removeAll(inputs.keySet());
            warnings.add("WARNING. Missing caller reports " + omitted
                    + ". Interpret overlap only among supplied reports. Supply all seven for a full comparison.");
        }
        warnings.add("WARNING. Confirm a single sample and consistent partner names. Only exact labels and "
                + "explicit aliases are matched. Pairs may span multiple breakpoints. No clinical, frequency "
                + "or retention inference is possible from these counts.");
    }

    private static void writeConsensus(Path dir, Map<Pair,List<Vote>> all) throws IOException {
        var sorted = new ArrayList<Consensus>();
        all.forEach((pair,votes) -> sorted.add(new Consensus(pair,votes)));
        sorted.sort(Comparator.comparingInt(Consensus::count).reversed()
                .thenComparingDouble(Consensus::mean)
                .thenComparing(c -> c.pair.first).thenComparing(c -> c.pair.second));
        Comparator<Vote> byRank = Comparator.comparingInt(Vote::rank).thenComparingInt(Vote::total)
                .thenComparing(Comparator.comparingLong((Vote v) -> v.entry.support()).reversed())
                .thenComparing(Vote::caller);
        try (var summary = output(dir,"consensus.tsv","first","second","callers","mean_rank","overlap","at_least_three");
             var evidence = output(dir,"evidence.tsv","first","second","caller","row","rank","total","support")) {
            for (Consensus group : sorted) {
                Pair p = group.pair;
                summary.printRecord(p.first,p.second,group.count(),group.mean(),group.count() >= 2,
                        group.count() >= MIN_TOOLS);
                group.votes.sort(byRank);
                for (Vote v : group.votes) {
                    evidence.printRecord(p.first,p.second,v.caller,v.entry.row(),v.rank,v.total,v.entry.support());
                }
            }
        }
    }
}
