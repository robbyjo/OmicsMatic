/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native ukbtools 0.11.3 relatedness pruning for R041. */
final class UkbtoolsCli {
    private UkbtoolsCli() {}
    private static final String HELP = """
            ukbtools prune --samples ELIGIBLE.tsv --pairs RELATEDNESS.txt [--cutoff 0.0884] --out NEW
              Supply unique eligible IDs under eid and whitespace-delimited ID1 ID2 HetHet IBS0 Kinship.
              The three-column form ID1 ID2 Kinship is also accepted. IDs are literal. Gzip uses .gz.
              Only Kinship > cutoff with both endpoints eligible enters pruning. NA kinship is dropped.
              Preserve pair order, column order and orientation. Greedy ties use first active occurrence
              by column. Each remaining pair loses ID2. Review removed.tsv, kept.tsv and decisions.tsv.
              SKIP3. Restore missing inputs. FAIL2. Check records and options. Retry with a fresh directory.
              See docs/literature/ukbtools.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("prune")) throw new IllegalArgumentException("Expected ukbtools prune");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("samples","pairs","cutoff","out"));
            return VariantScoreAnalysis.execute("ukbtools","prune",opts,out,err,
                    (dir,m,w) -> prune(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ukbtools --help.");
            return 2;
        }
    }

    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Set<String> UKB = Set.of("ID1","ID2","HetHet","IBS0","Kinship");
    private static final Set<String> SHORT = Set.of("ID1","ID2","Kinship");

    private static String id(String s, long row) throws IOException {
        if (s.isBlank() || s.equals("NA") || SPACE.matcher(s).find())
            throw new IOException("Invalid participant ID at record " + row);
        return s;
    }

    private static Set<String> samples(Path p) throws IOException {
        var ids = new LinkedHashSet<String>();
        try (var table = open(p,"eid")) {
            for (var r : table) {
                if (!ids.add(id(field(r,"eid"),r.getRecordNumber())))
                    throw new IOException("Duplicate eligible eid at record " + r.getRecordNumber());
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one eligible participant under eid");
        return ids;
    }

    private record Pair(long row, Person a, Person b) {
        boolean active() { return !a.removed && !b.removed; }
    }

    private static final class Person {
        final String eid;
        // Incidences follow tidyr::gather order, traversing one entire ID column at a time.
        final List<Pair> incident = new ArrayList<>();
        int first, degree;
        boolean removed;
        Person(String eid) { this.eid = eid; }

        void offer(PriorityQueue<Choice> queue, boolean id1First) {
            if (degree < 2) return;
            while (!incident.get(first).active()) first++;
            Pair p = incident.get(first);
            boolean fromFirst = (id1First ? p.a : p.b) == this;
            queue.add(new Choice(this,degree,fromFirst ? 0 : 1,p.row));
        }
    }

    // Snapshot both degree and the first surviving occurrence. An outdated degree is
    // discarded on extraction. No whole-graph sort is needed after each deletion.
    private record Choice(Person person, int degree, int column, long row) {}
    private record Decision(Person person, int degree, String rule, String column, long row) {}

    private static List<Decision> select(Collection<Person> people, List<Pair> pairs, boolean id1First) {
        for (Pair p : pairs) (id1First ? p.a : p.b).incident.add(p);
        for (Pair p : pairs) (id1First ? p.b : p.a).incident.add(p);
        var queue = new PriorityQueue<>(Comparator.comparingInt(Choice::degree).reversed()
                .thenComparingInt(Choice::column).thenComparingLong(Choice::row));
        for (Person p : people) {
            p.degree = p.incident.size();
            p.offer(queue,id1First);
        }
        var result = new ArrayList<Decision>();
        while (!queue.isEmpty()) {
            Choice best = queue.remove();
            Person p = best.person;
            if (p.removed || p.degree != best.degree) continue;
            result.add(new Decision(p,p.degree,"max-degree",
                    (best.column == 0) == id1First ? "ID1" : "ID2",best.row));
            p.removed = true;
            // Complete all decrements before offering a new rank. Repeated rows may
            // connect the same two IDs more than once.
            var changed = new HashSet<Person>();
            for (Pair edge : p.incident) {
                Person other = edge.a == p ? edge.b : edge.a;
                if (!other.removed) {
                    other.degree--;
                    changed.add(other);
                }
            }
            for (Person other : changed) other.offer(queue,id1First);
        }
        for (Pair edge : pairs) {
            if (!edge.active()) continue;
            if (edge.a.degree != 1 || edge.b.degree != 1)
                throw new IllegalStateException("Unresolved multi-pair participant");
            edge.b.removed = true;
            result.add(new Decision(edge.b,1,"final-ID2","ID2",edge.row));
        }
        return result;
    }

    private static void prune(Map<String,String> opts, Path dir, Map<String,Object> m,
                              List<String> warnings) throws IOException {
        double cutoff = FollowupSupport.number(opts,"cutoff",0.0884);
        var roster = input(opts,"samples");
        var related = input(opts,"pairs");
        var eligible = samples(roster.path());
        var people = new HashMap<String,Person>();
        var pairs = new ArrayList<Pair>();
        long rows = 0, missing = 0, outside = 0, below = 0, self = 0;
        boolean id1First;
        try (var reader = FollowupSupport.textReader(related.path())) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Supply a relatedness header");
            var h = List.of(SPACE.split(header.strip()));
            var names = new HashSet<>(h);
            if (h.size() != names.size() || !(names.equals(UKB) || names.equals(SHORT)))
                throw new IOException("Expected unique ID1 ID2 Kinship with optional HetHet and IBS0 columns");
            int a = h.indexOf("ID1"), b = h.indexOf("ID2"), k = h.indexOf("Kinship");
            id1First = a < b;
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                rows++;
                String[] fields = SPACE.split(line.strip());
                if (fields.length != h.size()) throw new IOException("Incorrect field count in pair record " + rows);
                String left = id(fields[a],rows), right = id(fields[b],rows);
                if (fields[k].equals("NA") || fields[k].equals("NaN")) { missing++; continue; }
                double kinship = number(fields[k],"Kinship at record " + rows);
                if (kinship <= cutoff) { below++; continue; }
                if (!eligible.contains(left) || !eligible.contains(right)) { outside++; continue; }
                if (left.equals(right)) self++;
                pairs.add(new Pair(rows,people.computeIfAbsent(left,Person::new),
                        people.computeIfAbsent(right,Person::new)));
            }
        }
        var decisions = select(people.values(),pairs,id1First);
        for (Pair edge : pairs) {
            if (edge.active()) throw new IllegalStateException("Unpruned related pair");
        }
        int kept = 0;
        try (var excluded = output(dir,"removed.tsv","eid");
             var included = output(dir,"kept.tsv","eid");
             var audit = output(dir,"decisions.tsv","step","eid","degree","rule","column","pair_record")) {
            int step = 0;
            for (Decision d : decisions) {
                excluded.printRecord(d.person.eid);
                audit.printRecord(++step,d.person.eid,d.degree,d.rule,d.column,d.row);
            }
            for (String eid : eligible) {
                Person p = people.get(eid);
                if (p == null || !p.removed) {
                    included.printRecord(eid);
                    kept++;
                }
            }
        }
        if (kept + decisions.size() != eligible.size()) throw new IllegalStateException("Participant count discrepancy");
        try (var summary = output(dir,"summary.tsv","cutoff","eligible","pairs","missing_kinship",
                "at_or_below_cutoff","outside_roster","used_pairs","removed","kept")) {
            summary.printRecord(cutoff,eligible.size(),rows,missing,below,outside,pairs.size(),decisions.size(),kept);
        }
        m.put("reference","ukbtools 0.11.3 ukb_gen_samples_to_remove");
        m.put("samples_sha256",roster.sha256());
        m.put("pairs_sha256",related.sha256());
        m.put("cutoff",cutoff);
        m.put("first_id_column",id1First ? "ID1" : "ID2");
        m.put("used_pairs",pairs.size());
        m.put("removed",decisions.size());
        m.put("kept",kept);
        if (missing != 0) warnings.add("WARNING. Dropped " + missing + " missing kinship values. Review omitted records.");
        if (self != 0) warnings.add("WARNING. Counted " + self + " self-pairs twice by endpoint. Check ID mapping.");
        if (pairs.isEmpty()) warnings.add("WARNING. No eligible pair above cutoff. Verify participant IDs and threshold.");
        else warnings.add("WARNING. Greedy selection depends on pair order and orientation. Repeated pairs count repeatedly. "
                + "Review decisions.tsv and check for duplicates. The retained set need not be the largest possible.");
        roster.check();
        related.check();
    }
}
