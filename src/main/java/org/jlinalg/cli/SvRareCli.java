/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R029 human Manta inversion prioritization using the SVRare-GEL interval metric. */
final class SvRareCli {
    private SvRareCli() {}
    private static final String HELP = """
            svrare inversions --calls CALLS.tsv --targets TARGETS.tsv --out NEW
              Use a complete cohort of GRCh38 MantaINV calls with one-based POS and END.
              CALLS columns: family sample chrom start end sv_id copies filter
              TARGETS columns: gene chrom start end cds_start cds_end hi (one row per coding exon)
              Groups at 80% intersection over union. Apparent allele count at most five.
              Checks HI=3 gene breakpoints, intragenic coding spans and NoPairSupport.
              SKIP3. Restore missing files. FAIL2. Check builds, coordinates and copy counts.
              Research screening only. See docs/literature/svrare.md for scope and assumptions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("inversions")) throw new IllegalArgumentException("Choose inversions");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("calls","targets","out"));
            return VariantScoreAnalysis.execute("svrare","inversions",options,out,err,(dir,m,w) -> {
                Pin calls = input(options,"calls"), targets = input(options,"targets");
                m.put("calls_sha256",calls.sha256());
                m.put("targets_sha256",targets.sha256());
                m.put("assembly","GRCh38");
                m.put("minimum_intersection_over_union",0.8);
                m.put("maximum_apparent_allele_count",5);
                var panel = panel(targets.path());
                var cohort = cohort(calls.path(),w);
                screen(cohort,panel,dir,m,w);
                calls.check();
                targets.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See svrare --help.");
            return 2;
        }
    }

    private record Span(int start, int end) implements Comparable<Span> {
        @Override public int compareTo(Span other) {
            int c = Integer.compare(start,other.start);
            return c!=0 ? c : Integer.compare(end,other.end);
        }
        boolean contains(int pos) { return start<=pos && pos<=end; }
        boolean spans(Span exon) { return start<=exon.start && exon.end<=end; }
    }
    private record Target(String gene, String chrom, Span region, List<Span> coding) {}
    private record Call(String family, String sample, String id, int copies, String filter) {}
    private record SampleCall(String sample, String id) {}

    private static String label(CSVRecord row, String key) throws IOException {
        String value = field(row,key);
        if (value.equals(".") || value.equals("NA"))
            throw new IOException("Missing " + key + " at row " + row.getRecordNumber());
        return value;
    }

    private static String chromosome(CSVRecord row) throws IOException {
        if (row.isMapped("assembly") && !field(row,"assembly").equals("GRCh38"))
            throw new IOException("Convert all coordinates to GRCh38 first");
        String c = field(row,"chrom");
        if (c.startsWith("chr")) c = c.substring(3);
        if (!c.matches("[1-9]|1[0-9]|2[0-2]|X|Y")) throw new IOException("Unexpected human chromosome " + c);
        return c;
    }

    private static Span span(CSVRecord row, String prefix) throws IOException {
        int start = positive(field(row,prefix+"start"),prefix+"start");
        int end = positive(field(row,prefix+"end"),prefix+"end");
        if (start>end || (start==end && prefix.isEmpty()))
            throw new IOException("Check " + prefix + "coordinates at row " + row.getRecordNumber());
        return new Span(start,end);
    }

    private static Map<String,List<Target>> panel(Path file) throws IOException {
        Map<String,Target> genes = new LinkedHashMap<>();
        try (var table = open(file,"chrom","start","end","gene","cds_start","cds_end","hi")) {
            for (var row : table) {
                String chrom = chromosome(row);
                String gene = label(row,"gene");
                if (!field(row,"hi").equals("3")) continue;
                Span region = span(row,""), exon = span(row,"cds_");
                if (!region.spans(exon)) throw new IOException("Coding coordinates outside " + gene);
                Target t = genes.computeIfAbsent(gene,g -> new Target(g,chrom,region,new ArrayList<>()));
                if (!t.chrom.equals(chrom) || !t.region.equals(region))
                    throw new IOException("Conflicting gene coordinates for " + gene);
                t.coding.add(exon);
            }
        }
        if (genes.isEmpty()) throw new IOException("Supply HI=3 targets with coding exon coordinates");
        Map<String,List<Target>> panel = new HashMap<>();
        for (Target t : genes.values()) panel.computeIfAbsent(t.chrom,k -> new ArrayList<>()).add(t);
        return panel;
    }

    private static Map<String,TreeMap<Span,List<Call>>> cohort(Path file, List<String> warnings) throws IOException {
        Map<String,TreeMap<Span,List<Call>>> result = new TreeMap<>();
        var pedigrees = new HashMap<String,String>();
        var ids = new HashSet<SampleCall>();
        int ignored = 0;
        try (var table = open(file,"chrom","start","end","sample","family","sv_id","copies","filter")) {
            for (var row : table) {
                String id = label(row,"sv_id");
                if (!id.equals("MantaINV") && !id.startsWith("MantaINV:")) { ignored++; continue; }
                String sample = label(row,"sample"), family = label(row,"family");
                if (!family.equals(pedigrees.computeIfAbsent(sample,k -> family)))
                    throw new IOException("Conflicting family for sample " + sample);
                if (!ids.add(new SampleCall(sample,id))) throw new IOException("Duplicate call ID for sample " + sample);
                int copies = positive(field(row,"copies"),"copies");
                if (copies>2) throw new IOException("Specify one or two alternate copies for each carrier");
                String filter = label(row,"filter");
                if (filter.contains(";") && Arrays.asList(filter.split(";")).contains("PASS"))
                    throw new IOException("PASS cannot be combined with failure flags");
                var call = new Call(family,sample,id,copies,filter);
                result.computeIfAbsent(chromosome(row),k -> new TreeMap<>())
                        .computeIfAbsent(span(row,""),k -> new ArrayList<>()).add(call);
            }
        }
        if (ignored>0) warnings.add("Ignored " + ignored + " non-MantaINV rows. Check the supplied Manta identifiers.");
        if (result.isEmpty()) throw new IOException("Supply MantaINV calls for the cohort");
        return result;
    }

    private static int root(int[] parent, int i) {
        while (parent[i]!=i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }

    // SVRare's DBSCAN clusters distinct coordinates. With min_samples=2 every
    // neighbor pair consists of core points. Noise is emitted as singletons.
    private static Collection<List<Span>> cluster(List<Span> spans) {
        int n = spans.size();
        int[] parent = new int[n];
        for (int i=0; i<n; i++) parent[i]=i;
        for (int i=0; i<n; i++) {
            Span a = spans.get(i);
            for (int j=i+1; j<n; j++) {
                Span b = spans.get(j);
                // Beyond this start even a fully nested event cannot reach 80%.
                if (5L*(b.start-a.start) > a.end-a.start) break;
                int shared = Math.min(a.end,b.end)-b.start;
                int union = Math.max(a.end,b.end)-a.start;
                if (5L*shared>=4L*union) parent[root(parent,j)] = root(parent,i);
            }
        }
        Map<Integer,List<Span>> clusters = new LinkedHashMap<>();
        for (int i=0; i<n; i++) clusters.computeIfAbsent(root(parent,i),k -> new ArrayList<>()).add(spans.get(i));
        return clusters.values();
    }

    private static void screen(Map<String,TreeMap<Span,List<Call>>> cohort, Map<String,List<Target>> panel,
                               Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int index = 0, calls = 0, rare = 0, selected = 0, flagged = 0, repeat = 0;
        try (var summary = output(dir,"clusters.tsv","cluster","chrom","outer_start","outer_end","calls","participants","families","apparent_ac","rare");
             var audit = output(dir,"screen.tsv","cluster","family","sample","sv_id","chrom","start","end","copies","filter","status");
             var hits = output(dir,"prioritized.tsv","cluster","family","sample","sv_id","chrom","start","end","gene","criterion","filter","apparent_ac")) {
            for (var entry : cohort.entrySet()) {
                String chrom = entry.getKey();
                var bySpan = entry.getValue();
                var targets = panel.getOrDefault(chrom,List.of());
                for (var members : cluster(new ArrayList<>(bySpan.keySet()))) {
                    String id = "INV" + (++index);
                    var samples = new HashMap<String,Integer>();
                    var families = new HashSet<String>();
                    int right = 0, size = 0;
                    long ac = 0;
                    for (Span span : members) {
                        right = Math.max(right,span.end);
                        for (Call call : bySpan.get(span)) {
                            size++;
                            families.add(call.family);
                            Integer previous = samples.putIfAbsent(call.sample,call.copies);
                            if (previous==null) ac+=call.copies;
                            else if (previous!=call.copies)
                                throw new IOException("Conflicting alternate copies within " + id + " for " + call.sample);
                            else repeat++;
                        }
                    }
                    summary.printRecord(id,chrom,members.get(0).start,right,size,samples.size(),families.size(),ac,ac<=5);
                    if (ac<=5) rare++;
                    calls+=size;
                    for (Span span : members) {
                        for (Call call : bySpan.get(span)) {
                            String status = "above_ac_limit";
                            boolean noPair = Arrays.asList(call.filter.split(";")).contains("NoPairSupport");
                            if (!noPair && !call.filter.equals("PASS")) flagged++;
                            if (ac<=5 && noPair) status = "no_pair_support";
                            else if (ac<=5) {
                                boolean inside = false, hit = false;
                                for (Target target : targets) {
                                    boolean a = target.region.contains(span.start), b = target.region.contains(span.end);
                                    if (!a && !b) continue;
                                    inside = true;
                                    if (a && b && target.coding.stream().noneMatch(span::spans)) continue;
                                    hits.printRecord(id,call.family,call.sample,call.id,chrom,span.start,span.end,target.gene,
                                            a && b ? "coding_exon" : "one_breakpoint",call.filter,ac);
                                    hit = true;
                                }
                                if (hit) selected++;
                                status = hit ? "prioritized" : inside ? "no_coding_exon_spanned" : "no_target_breakpoint";
                            }
                            audit.printRecord(id,call.family,call.sample,call.id,chrom,span.start,span.end,call.copies,call.filter,status);
                        }
                    }
                }
            }
        }
        manifest.put("inversion_calls",calls);
        manifest.put("clusters",index);
        manifest.put("rare_clusters",rare);
        manifest.put("prioritized_calls",selected);
        if (flagged>0) warnings.add("Review FILTER for " + flagged + " calls carrying other Manta flags. Only NoPairSupport excludes by FILTER.");
        if (repeat>0) warnings.add("Counted each carrier once per cluster. Review " + repeat + " additional within-sample calls in screen.tsv.");
        if (selected==0) warnings.add("No calls passed. Check panel coverage, genome build and filter reasons in screen.tsv.");
    }
}
