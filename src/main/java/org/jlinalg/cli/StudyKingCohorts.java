/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Compare an ordered KING report with explicit decisions on unordered pairs. */
final class StudyKingCohorts {
    private StudyKingCohorts() {}

    private record Sample(String fid, String iid) {}
    private record Pair(Sample first, Sample second) {
        Pair reverse() { return new Pair(second, first); }
        Pair key() {
            int order = first.fid.compareTo(second.fid);
            return (order < 0 || order == 0 && first.iid.compareTo(second.iid) < 0) ? this : reverse();
        }
    }
    private static final String[] IDS = {"FID1", "ID1", "FID2", "ID2"};
    private static final String[] CON = {"FID1","ID1","FID2","ID2","N","N_IBS0","N_IBS1","N_IBS2",
            "Concord","HomConc","HetConc"};
    private static final String[] REVIEW = {"FID1","ID1","FID2","ID2","DECISION"};
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setIgnoreEmptyLines(false).setQuote(null).get();

    private static String token(CSVRecord row, String name) throws IOException {
        String s = field(row, name);
        if (s.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c) || c == '"'))
            throw new IOException("Check whitespace, quotes or control characters in " + name + " at row " + row.getRecordNumber());
        return s;
    }

    private static Map<Sample,String> groups(Path file, String preferred) throws IOException {
        var roster = new LinkedHashMap<Sample,String>();
        try (var t = open(file, TSV, "FID", "IID", "GROUP")) {
            for (var r : t) {
                var s = new Sample(token(r, "FID"), token(r, "IID"));
                if (roster.putIfAbsent(s, token(r, "GROUP")) != null)
                    throw new IOException("Duplicate FID IID in --roster at row " + r.getRecordNumber());
            }
        }
        var groups = new HashSet<>(roster.values());
        if (groups.size() != 2 || !groups.contains(preferred))
            throw new IOException("Supply two distinct cohort labels in --roster including the exact --prefer-group value");
        return roster;
    }

    private static Pair pair(CSVRecord r, Map<Sample,String> roster) throws IOException {
        var a = new Sample(token(r, "FID1"), token(r, "ID1"));
        var b = new Sample(token(r, "FID2"), token(r, "ID2"));
        if (a.equals(b) || !roster.containsKey(a) || !roster.containsKey(b))
            throw new IOException("Self-pair or FID IID absent from --roster at row " + r.getRecordNumber());
        return new Pair(a,b);
    }

    private static void concordance(CSVRecord r) throws IOException {
        int n = positive(field(r, "N"), "N");
        int a = Integer.parseInt(field(r, "N_IBS0")), b = Integer.parseInt(field(r, "N_IBS1"));
        int c = Integer.parseInt(field(r, "N_IBS2"));
        if (a < 0 || b < 0 || c < 0 || (long)a + b + c != n)
            throw new IOException("Invalid IBS counts in .con at row " + r.getRecordNumber());
        for (String name : List.of("Concord", "HomConc", "HetConc")) {
            double v = number(field(r,name), name);
            if (v < 0 || v > 1 || name.equals("Concord") && Math.abs(v - (double)c/n) > 0.000005000001)
                throw new IOException("Check .con " + name + " and counts at row " + r.getRecordNumber());
        }
    }

    private static final class Decisions {
        final Map<Pair,String> actions = new HashMap<>();
        final Set<Sample> required = new HashSet<>(), removed = new HashSet<>();
        final Set<Sample> confirmed = new HashSet<>();

        void read(Path file, Map<Sample,String> roster, String preferred, Set<Pair> observed) throws IOException {
            int pending = 0;
            try (var t = open(file, TSV, REVIEW)) {
                for (var r : t) {
                    Pair p = pair(r, roster);
                    Pair key = p.key();
                    String action = token(r, "DECISION");
                    if (!observed.contains(key) || actions.containsKey(key))
                        throw new IOException("Unknown or repeated unordered pair in --review at row " + r.getRecordNumber());
                    Sample keep = null;
                    switch (action) {
                        case "pending" -> pending++;
                        case "distinct" -> { /* This pair imposes no exclusion. */ }
                        case "same-person" -> {
                            if (roster.get(p.first).equals(roster.get(p.second)))
                                throw new IOException("Cohort preference cannot resolve a same-cohort pair. Review row " + r.getRecordNumber());
                            if (!confirmed.add(p.first) || !confirmed.add(p.second))
                                throw new IOException("Ambiguous identity with multiple matches. Resolve the overlap before selection");
                            keep = roster.get(p.first).equals(preferred) ? p.first : p.second;
                        }
                        case "keep-first" -> keep = p.first;
                        case "keep-second" -> keep = p.second;
                        default -> throw new IOException("Unknown --review decision at row " + r.getRecordNumber()
                                + ". Use pending, same-person, distinct, keep-first or keep-second");
                    }
                    if (keep != null) {
                        required.add(keep);
                        removed.add(keep.equals(p.first) ? p.second : p.first);
                        if (action.startsWith("keep-"))
                            action = keep.equals(key.first) ? "keep-first" : "keep-second";
                    }
                    actions.put(key, action);
                }
            }
            if (actions.size() != observed.size()) throw new IOException("Supply one review per unique unordered pair");
            if (!Collections.disjoint(removed,required))
                throw new IOException("Conflicting review choices require the same record to be retained and removed");
            if (pending != 0) throw new VariantScoreAnalysis.Unavailable(pending
                    + " pair decisions pending. Complete --review before selecting records");
        }

        String label(Pair p) {
            String a = actions.getOrDefault(p.key(), "pending");
            if (p.equals(p.key())) return a;
            return switch (a) {
                case "keep-first" -> "keep-second";
                case "keep-second" -> "keep-first";
                default -> a;
            };
        }
    }

    private static final String[] SEG = {"FID1","ID1","FID2","ID2","IBD1Seg","IBD2Seg","PropIBD","InfType"};

    private static void segments(CSVRecord row) throws IOException {
        double one = number(field(row,"IBD1Seg"), "IBD1Seg");
        double two = number(field(row,"IBD2Seg"), "IBD2Seg");
        double prop = number(field(row,"PropIBD"), "PropIBD");
        if (one < 0 || two < 0 || one > 1 || two > 1 || one + two > 1.00011 || prop < 0 || prop > 1
                || Math.abs(0.5 * one + two - prop) > 0.000126)
            throw new IOException("Inconsistent IBD proportions at row " + row.getRecordNumber());
        token(row,"InfType");
    }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var rp = input(opts, "roster");
        String preferred = FollowupSupport.required(opts,"prefer-group");
        var roster = groups(rp.path(), preferred);
        manifest.put("roster_sha256", rp.sha256());
        manifest.put("preferred_group", preferred);
        String source = FollowupSupport.required(opts,"source");
        manifest.put("source", source);
        boolean original = source.equals("king227");
        if (original) {
            source = FollowupSupport.required(opts, "report");
            if (!Set.of("seg","con").contains(source))
                throw new IOException("For KING 2.2.7 choose --report seg or con");
            var labels = new LinkedHashMap<String,String>();
            roster.forEach((k,v) -> labels.put(k.fid + "\t" + k.iid, v));
            path = KingCohortRuntime.run(path,dir,opts,manifest,warnings,labels);
        } else if (opts.containsKey("report") || opts.containsKey("king") || opts.containsKey("timeout")) {
            throw new IOException("Use --report, --king and --timeout only with --source king227");
        }
        String[] header = switch (source) {
            case "con" -> CON;
            case "kin0" -> IDS;
            case "seg" -> SEG;
            default -> throw new IOException("Use --source kin0, seg, con or king227");
        };
        manifest.put("report_type", source);
        var report = Pin.read(path);
        manifest.put("report_sha256", report.sha256());
        var pairs = new LinkedHashMap<Pair,Pair>();
        var seconds = new HashMap<Sample,Integer>();
        int lines = 0, sameGroup = 0, preferredSecond = 0;
        boolean kin = source.equals("kin0");
        try (var table = open(path, TSV, header);
             var export = kin ? Files.newBufferedWriter(dir.resolve("second-ids.txt")) : null;
             var trace = output(dir,"pairs.tsv","ROW","FID1","ID1","GROUP1","FID2","ID2","GROUP2","WITHIN","PREFERRED_SECOND")) {
            if (kin && (table.getHeaderNames().containsAll(List.of(CON)) || table.getHeaderNames().containsAll(List.of(SEG))))
                throw new IOException("Detected .con or .seg columns. Specify the actual --source and supply a separate .kin0 for the R export");
            for (var row : table) {
                Pair p = pair(row,roster);
                if (source.equals("con")) concordance(row);
                if (source.equals("seg")) segments(row);
                if (++lines > 2_000_000) throw new IOException("KING report exceeds two million rows. Review the input cohort");
                pairs.putIfAbsent(p.key(), p);
                Sample a = p.first, b = p.second;
                boolean within = roster.get(a).equals(roster.get(b));
                boolean favored = preferred.equals(roster.get(b));
                if (within) sameGroup++;
                if (favored) preferredSecond++;
                trace.printRecord(lines,a.fid,a.iid,roster.get(a),b.fid,b.iid,roster.get(b),within,favored);
                if (kin) {
                    seconds.merge(b,1,Integer::sum);
                    export.write(b.fid + " " + b.iid + "\n");
                }
            }
        }
        report.check();
        rp.check();
        manifest.put("roster_records", roster.size());
        manifest.put("pair_rows", lines);
        manifest.put("unique_pairs", pairs.size());
        manifest.put("same_group_rows", sameGroup);
        manifest.put("preferred_second_rows", preferredSecond);
        warnings.add("Keep individual records private. A KING match can represent relatives or identical twins. "
                + "Confirm shared identities independently and check roster and pair coverage.");
        if (lines == 0) warnings.add("Header only. No candidates were reported. Check upstream filters and report completeness.");
        if (sameGroup > 0) warnings.add(sameGroup + " same-cohort rows. Cohort preference cannot choose between these samples.");
        if (lines != pairs.size()) warnings.add("Repeated pairs in the report. Review each unordered pair once.");
        if (kin) {
            warnings.add("second-ids.txt follows report order, including repeats and " + preferredSecond
                    + " preferred-cohort entries. It is a diagnostic export. Do not use it as an exclusion list."
                    + " IDs are literal text. Check for numeric conversion in the original R reader.");
        } else if (source.equals("seg")) {
            warnings.add("The segment report is a .seg file. The P130 R script reads a separate .kin0 file. "
                    + "Supply that report using --source kin0 for the second-ID export.");
        }
        var decisions = new Decisions();
        boolean reviewed = opts.containsKey("review");
        if (reviewed) {
            var pin = input(opts, "review");
            decisions.read(pin.path(),roster,preferred,pairs.keySet());
            pin.check();
            manifest.put("review_sha256",pin.sha256());
        }
        try (var trace = output(dir, "review.tsv", REVIEW)) {
            for (Pair p : pairs.values())
                trace.printRecord(p.first.fid,p.first.iid,p.second.fid,p.second.iid,decisions.label(p));
        }
        manifest.put("reviewed", reviewed);
        if (!reviewed) {
            warnings.add("PREVIEW ONLY. Fill in DECISION in a copy of review.tsv, then rerun with --review in a new directory. "
                    + "No keep or remove list was written. See docs/literature/king-cohorts.md.");
            return;
        }
        int disagreements = 0;
        try (var kept = output(dir, "keep.tsv", "FID", "IID");
             var removed = output(dir, "remove.tsv", "FID", "IID");
             var ledger = output(dir, "members.tsv", "FID", "IID", "GROUP", "REVIEWED_ACTION",
                     "SECOND_ID_ROWS", "DIFFERS_FROM_SECOND_ID_EXCLUSION")) {
            for (var entry : roster.entrySet()) {
                Sample s = entry.getKey();
                boolean drop = decisions.removed.contains(s);
                int count = seconds.getOrDefault(s,0);
                boolean differs = drop != (count > 0);
                if (kin && differs) disagreements++;
                (drop ? removed : kept).printRecord(s.fid,s.iid);
                ledger.printRecord(s.fid,s.iid,entry.getValue(),drop ? "remove" : "keep",
                        kin ? Integer.toString(count) : "NA",kin ? Boolean.toString(differs) : "NA");
            }
        }
        manifest.put("kept",roster.size()-decisions.removed.size());
        manifest.put("removed",decisions.removed.size());
        manifest.put("confirmed_overlaps",decisions.confirmed.size()/2);
        if (kin) {
            manifest.put("second_id_disagreements",disagreements);
            if (disagreements != 0) warnings.add(disagreements + " records would differ if all second IDs were removed. "
                    + "Inspect members.tsv before applying the reviewed partition.");
        }
    }
}
