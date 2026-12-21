/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.PhmTables.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** R006. Keep the patient denominator independent of the optional event descriptions. */
final class CnaBurden {
    private CnaBurden() {}
    static final Set<String> OPTIONS = Set.of("workbook","counts","details","segments","compare");
    static final String HELP = """
        gatk-tools --method cna-burden --workbook R006.xlsx --out NEW
          Or --counts counts.tsv [--details details.tsv] or --segments manifest.tsv
          Optional --compare true for exploratory group tests. Read WARNINGS.md.
          Each sample contributes once. No new LOH calls or Churchill execution.
          Missing inputs SKIP3. Invalid data FAIL2. See docs/literature/cna-burden.md.
        """;
    record Event(String chrom, String kind) {}
    private record Patient(String group, int count) {}
    private static final Pattern EVENT = Pattern.compile(
            "chr ([1-9]|1[0-9]|2[0-2]|X|Y): (CN-LOH|loss, -1 copy|gain, \\+1 copy)");
    private static final String PAPER = "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06";
    private final Map<String,Patient> patients = new LinkedHashMap<>();
    private final Map<String,List<Event>> details = new HashMap<>();

    static int run(Map<String,String> opts, PrintStream out, PrintStream err) {
        return execute("gatk-tools","cna-burden",opts,out,err,
                (dir,m,w) -> new CnaBurden().analyze(opts,dir,m,w));
    }

    private static Pin input(Map<String,String> o, String name, Map<String,Object> m) throws IOException {
        var p = Pin.read(Path.of(FollowupSupport.required(o,name)));
        m.put(name+"_sha256",p.sha256());
        return p;
    }

    private static void token(String value, String field) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.equals("NA")
                || value.indexOf('\uFFFD')>=0 || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply a complete literal "+field+" without padding or controls");
    }

    private static int count(String s) throws IOException {
        if (s.matches("[0-9]+")) {
            try { return Integer.parseInt(s); } catch (NumberFormatException ignored) {}
        }
        throw new IOException("Each event count must be a nonnegative 32-bit integer");
    }

    void add(String id, String group, int count) throws IOException {
        token(id,"sample ID");
        token(group,"group");
        if (group.equals("ALL")) throw new IOException("The label ALL is reserved for the complete cohort");
        if (patients.putIfAbsent(id,new Patient(group,count))!=null)
            throw new IOException("Duplicate sample. Supply exactly one count per patient");
    }

    void detail(String id, int count, List<Event> calls) throws IOException {
        Patient p = patients.get(id);
        if (p==null) throw new IOException("Unmatched detail sample. Check the cohort mapping");
        if (count!=p.count || calls.size()!=count)
            throw new IOException("Event totals disagree. Review the count and detail records");
        if (details.putIfAbsent(id,List.copyOf(calls))!=null) throw new IOException("Duplicate detail sample");
    }

    private void row(List<String> r, boolean isDetail) throws IOException {
        String id = r.get(0), field = r.get(1);
        int n = count(r.get(2));
        if (!isDetail) { add(id,field,n); return; }
        token(id,"detail ID");
        var events = new ArrayList<Event>();
        if (!field.equals("cytogenetically normal")) {
            for (String entry : field.split(", (?=chr )",-1)) {
                var match = EVENT.matcher(entry);
                if (!match.matches()) throw new IOException("Unrecognized event. Use the Supplementary Table 6 notation");
                String kind = match.group(2);
                events.add(new Event(match.group(1),kind.split(",",2)[0]));
            }
        }
        detail(id,n,events);
    }

    private void read(Pin file, boolean isDetail) throws IOException {
        var names = isDetail ? List.of("sample","events","count") : List.of("sample","group","count");
        try (var rows = open(file.path(),"sample","count")) {
            if (!rows.getHeaderNames().equals(names)) throw new IOException("Expected TSV columns "+names);
            for (var r : rows) row(List.of(field(r,"sample"),field(r,names.get(1)),field(r,"count")),isDetail);
        }
        file.check();
    }

    private void analyze(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings)
            throws IOException {
        for (String k : opts.keySet()) if (!OPTIONS.contains(k) && !Set.of("method","out").contains(k))
            throw new IOException("Unexpected --"+k+" for cna-burden");
        if (List.of("workbook","counts","segments").stream().filter(opts::containsKey).count()!=1
                || opts.containsKey("details") && !opts.containsKey("counts"))
            throw new IOException("Choose --workbook, --counts [--details] or --segments exclusively");
        boolean tests = switch (opts.getOrDefault("compare","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Choose --compare true or false");
        };
        if (opts.containsKey("workbook")) {
            Pin book = input(opts,"workbook",m);
            for (var r : CnaBurdenWorkbook.read(book.path(),5)) row(r,false);
            for (var r : CnaBurdenWorkbook.read(book.path(),6)) row(r,true);
            book.check();
            boolean published = PAPER.equals(book.sha256());
            m.put("pinned_r006_workbook",published);
            if (published) {
                warnings.add("R006 group conflict. Table 5 counts are 21 Favorable, 57 Intermediate and 22 Adverse. "
                        +"Main Table 1 gives 41, 22 and 37. Use only the supplied labels and resolve the discrepancy with the authors.");
                warnings.add("R006 CN-AML counts differ. Supplementary Table 6 has 37, main Table 1 has 38 and the text has 39. "
                        +"All 37 detailed samples appear in Table 5 as Intermediate. Never add the tables.");
            } else warnings.add("This workbook differs from the pinned R006 supplement. Confirm the labels, rows and definitions.");
        } else if (opts.containsKey("segments")) {
            CnaBurdenRegions.read(input(opts,"segments",m),this,m,warnings);
        } else {
            read(input(opts,"counts",m),false);
            if (opts.containsKey("details")) read(input(opts,"details",m),true);
        }
        if (patients.isEmpty() || (!opts.containsKey("counts") || opts.containsKey("details")) && details.isEmpty())
            throw new IOException("Expected data in every supplied table");
        if (details.size()<patients.size())
            warnings.add("Chromosome details are unavailable for "+(patients.size()-details.size())
                    +" samples. Missing detail does not indicate zero events.");
        warnings.add("Protect small cells. Counts describe this cohort only. Churchill was not run. No copy-neutral LOH was inferred.");
        var groups = new TreeMap<String,List<Integer>>();
        patients.values().forEach(p -> groups.computeIfAbsent(p.group,k -> new ArrayList<>()).add(p.count));
        m.put("samples",patients.size());
        m.put("detailed_samples",details.size());
        m.put("groups",groups.size());
        m.put("exploratory_comparisons",tests);
        report(dir,groups);
        if (tests) {
            warnings.add("Exploratory comparisons only. No CNA group P values were supplied in R006 Tables 5 and 6. "
                    +"Verify group assignments and independence before interpreting differences.");
            CnaBurdenStats.write(dir,groups,warnings);
        }
    }

    private void report(Path dir, Map<String,List<Integer>> groups) throws IOException {
        try (var summary = output(dir,"burden.tsv","scope","group","samples","events","positive","zero",
                     "prevalence","minimum","median","maximum","detailed_samples","detailed_events",
                     "without_detail","events_without_detail");
             var distribution = output(dir,"distribution.tsv","scope","group","count","samples");
             var classes = output(dir,"classes.tsv","scope","group","class","events","positive","detailed_samples");
             var chromosomes = output(dir,"chromosomes.tsv","scope","group","chromosome","class","events","positive","detailed_samples")) {
            List<String> labels = new ArrayList<>(groups.keySet());
            labels.add(0,"ALL");
            for (String label : labels) {
                List<Patient> cohort = new ArrayList<>();
                List<List<Event>> matched = new ArrayList<>();
                for (var entry : patients.entrySet()) {
                    Patient p = entry.getValue();
                    if (!label.equals("ALL") && !p.group.equals(label)) continue;
                    cohort.add(p);
                    var calls = details.get(entry.getKey());
                    if (calls!=null) matched.add(calls);
                }
                long events = matched.stream().mapToLong(List::size).sum();
                describe(summary,distribution,"cohort",label,cohort.stream().mapToInt(Patient::count).toArray(),
                        matched.size(),events);
                if (matched.isEmpty()) continue;
                describe(summary,distribution,"detail",label,matched.stream().mapToInt(List::size).toArray(),
                        matched.size(),events);
                Map<String,Tally> byClass = new TreeMap<>();
                Map<String,Map<String,Tally>> byChrom = new TreeMap<>();
                for (int i=0;i<matched.size();i++) for (var event : matched.get(i)) {
                    byClass.computeIfAbsent(event.kind,k -> new Tally()).add(i);
                    byChrom.computeIfAbsent(event.chrom,k -> new TreeMap<>())
                            .computeIfAbsent(event.kind,k -> new Tally()).add(i);
                }
                for (var e : byClass.entrySet())
                    classes.printRecord("detail",label,e.getKey(),e.getValue().events,e.getValue().positive,matched.size());
                for (var chr : byChrom.entrySet()) for (var e : chr.getValue().entrySet())
                    chromosomes.printRecord("detail",label,chr.getKey(),e.getKey(),
                            e.getValue().events,e.getValue().positive,matched.size());
            }
        }
    }

    /** Calls from one patient are contiguous, including repeated events of the same class. */
    private static final class Tally {
        int last = -1, positive;
        long events;
        void add(int person) {
            events++;
            if (person!=last) { positive++; last = person; }
        }
    }

    private static void describe(TableWriter summary, TableWriter distribution, String scope, String label,
                                 int[] counts, int detailed, long events) throws IOException {
        Arrays.sort(counts);
        int n = counts.length, positive = 0;
        long total = 0;
        for (int i=0;i<n;) {
            int j = i+1;
            while (j<n && counts[j]==counts[i]) j++;
            distribution.printRecord(scope,label,counts[i],j-i);
            if (counts[i]>0) positive += j-i;
            total += (long)(j-i)*counts[i];
            i = j;
        }
        double median = (counts[(n-1)/2]+(long)counts[n/2])/2.0;
        summary.printRecord(scope,label,n,total,positive,n-positive,positive/(double)n,counts[0],median,
                counts[n-1],detailed,events,n-detailed,total-events);
    }
}
