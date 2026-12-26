/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.P042HrCalls.Event;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P042 Figure 2D/E, starting with supplied HRD probabilities and annotated paired calls. */
final class P042HrPathway {
    private P042HrPathway() {}
    static final String HELP = """
            p042-somatic-qc hr-pathway --scores scores.tsv --pairs pairs.tsv --out NEW
            Scores: tumor_id, prop, pam50. Supply precomputed probabilities, not percentages.
            Pairs: tumor_id, segments, snv, ind, fsn, tsb, cnv, pm, delly, melt.
            Use tab separators. Resolve file paths relative to pairs.tsv. Use complete matched inputs.
            Figure 2 uses prop > 0.20. The supplement includes 0.20. Review boundary cases.
            This analyzes supplied calls. It does not run CancerVision or estimate HRD.
            See docs/literature/p042-hr-pathway.md and WARNINGS.md before interpretation.
            """;
    private static final List<String> PAIRS = List.of("tumor_id","segments","snv","ind","fsn","tsb","cnv",
            "pm","delly","melt");
    private static final Set<String> PANEL = Set.of("BRCA1","BRCA2","ATM","BARD1","BRIP1","CHEK2","NBN",
            "PALB2","RAD51","RAD51B","RAD51C","RAD51D");
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    private static final BigDecimal CUTOFF = new BigDecimal("0.20");
    private record Score(String prop, String pam, int boundary) {}
    private record Segment(int end, int minor) {}
    private record Group(String source, String gene) {}
    private record GeneCount(String source, String gene, String type) {}
    private record Subtype(String pam, boolean high) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args, Set.of("scores","pairs","out"));
        return VariantScoreAnalysis.execute("p042-somatic-qc","hr-pathway",opts,out,err,
                (dir,meta,warnings) -> analyze(opts,dir,meta,warnings));
    }

    private static String token(CSVRecord row, String field) throws IOException {
        String s = field(row,field);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Remove padding and control characters in " + field);
        return s;
    }

    private static Map<String,Score> scores(Pin pin) throws IOException {
        var result = new LinkedHashMap<String,Score>();
        try (var table = open(pin.path(),TSV,"tumor_id","prop","pam50")) {
            if (!table.getHeaderNames().equals(List.of("tumor_id","prop","pam50")))
                throw new IOException("Expected tumor_id, prop and pam50");
            for (var row : table) {
                String id = token(row,"tumor_id"), prop = token(row,"prop"), pam = token(row,"pam50");
                BigDecimal value;
                try { value = new BigDecimal(prop); }
                catch (NumberFormatException e) { throw new IOException("Expected a finite decimal prop"); }
                if (value.signum()<0 || value.compareTo(BigDecimal.ONE)>0)
                    throw new IOException("Use fractions in [0,1] for prop");
                if (id.equals("NA") || result.put(id,new Score(prop,pam,value.compareTo(CUTOFF))) != null)
                    throw new IOException("Supply distinct nonmissing tumor IDs in scores.tsv");
            }
        }
        if (result.isEmpty()) throw new IOException("No scores to analyze");
        return result;
    }

    private static Map<String,Map<String,Path>> pairs(Pin pin) throws IOException {
        var pairs = new LinkedHashMap<String,Map<String,Path>>();
        try (var table = open(pin.path(),TSV,"tumor_id")) {
            if (!table.getHeaderNames().equals(PAIRS)) throw new IOException("Expected pair columns "+PAIRS);
            for (var row : table) {
                String id = token(row,"tumor_id");
                var files = new LinkedHashMap<String,Path>();
                for (String key : PAIRS.subList(1,PAIRS.size()))
                    files.put(key,pin.path().resolveSibling(token(row,key)).normalize());
                if (pairs.put(id,files) != null) throw new IOException("Duplicate tumor in --pairs");
            }
        }
        return pairs;
    }

    private static Map<String,NavigableMap<Integer,Segment>> segments(Path path) throws IOException {
        var map = new HashMap<String,NavigableMap<Integer,Segment>>();
        try (var table = open(path,TSV,"#CHROM","start_pos","end_pos","majCN","minCN")) {
            for (var row : table) {
                String chrom = token(row,"#CHROM");
                int start = positive(token(row,"start_pos"),"start_pos");
                int end = positive(token(row,"end_pos"),"end_pos");
                int major = Integer.parseInt(token(row,"majCN"));
                int minor = Integer.parseInt(token(row,"minCN"));
                if (start>end || major<minor || minor<0)
                    throw new IOException("Check inclusive segment bounds and integer majCN >= minCN >= 0");
                var chr = map.computeIfAbsent(chrom,k -> new TreeMap<>());
                var prev = chr.floorEntry(end);
                if (prev != null && prev.getValue().end >= start)
                    throw new IOException("Overlapping segments. Supply disjoint inclusive intervals");
                chr.put(start,new Segment(end,minor));
            }
        }
        if (map.isEmpty()) throw new IOException("Supply copy-number segments before assessing LOH");
        return map;
    }

    private static Segment find(Map<String,NavigableMap<Integer,Segment>> map, Event event) {
        var chr = map.get(event.chrom());
        if (chr == null) return null;
        var hit = chr.floorEntry(event.pos());
        return hit == null || hit.getValue().end < event.pos() ? null : hit.getValue();
    }

    // Figure 2E replaces the entire string on each match. The first matching class wins.
    private static String classify(String combined) {
        for (String type : List.of("BND","DUP","INV","DEL","PM"))
            if (combined.contains(type)) return type;
        return combined;
    }

    private static String category(Map<String,String> genes) {
        if (genes.containsKey("BRCA1")) return "BRCA1";
        if (genes.containsKey("BRCA2")) return "BRCA2";
        return genes.isEmpty() ? "NA" : "Others";
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        Pin scoreFile = input(opts,"scores"), pairFile = input(opts,"pairs");
        var scores = scores(scoreFile);
        var pairs = pairs(pairFile);
        if (!scores.keySet().equals(pairs.keySet()))
            throw new IOException("Match tumor IDs exactly between --scores and --pairs. Do not treat missing calls as negative");
        meta.put("input_sha256",Map.of("scores",scoreFile.sha256(),"pairs",pairFile.sha256()));
        meta.put("study","P042, Figure 2D/E");
        meta.put("source_revision","ff4d27a3d5f78dae7ffa6587943a315dce12d6fe");
        meta.put("method","Native postprocessing of supplied HRD scores and annotated calls");
        meta.put("threshold","prop > 0.20");
        meta.put("tumors",scores.size());
        warnings.add("WARNING. Supplied scores and annotated calls only. The proprietary HRD model and "
                + "CancerVision calling were not run. Check pairing, assembly, allele-specific copy numbers "
                + "and the original annotations. Keep all tumor-level outputs private.");
        var geneCounts = new LinkedHashMap<GeneCount,Integer>();
        var subtypes = new LinkedHashMap<Subtype,Integer>();
        int boundary = 0, positive = 0, uncovered = 0, excluded = 0, ordinal = 0;
        try (var events = output(dir,"events.tsv","tumor_id","source","chrom","pos","gene","type","minCN","overlap");
             var inputs = output(dir,"inputs.tsv","tumor_id","input","sha256");
             var collapsed = output(dir,"calls.tsv","tumor_id","source","gene","events","panel","figure_2d","figure_2e");
             var samples = output(dir,"samples.tsv","tumor_id","prop","pam50","hrd","germline","somatic","selected_source")) {
            for (var entry : scores.entrySet()) {
                String id = entry.getKey();
                Score score = entry.getValue();
                ordinal++;
                boolean high = score.boundary > 0;
                if (high) positive++;
                if (score.boundary == 0) boundary++;
                if (!Set.of("NA","Normal").contains(score.pam))
                    subtypes.merge(new Subtype(score.pam,high),1,Integer::sum);
                else excluded++;

                var files = pairs.get(id);
                var pins = new ArrayList<Pin>();
                for (var file : files.entrySet()) {
                    Pin pin = Pin.read(file.getValue());
                    pins.add(pin);
                    inputs.printRecord(id,file.getKey(),pin.sha256());
                }
                var intervals = segments(files.get("segments"));
                var issues = new ArrayList<String>();
                var grouped = new LinkedHashMap<Group,Set<String>>();
                for (Event event : P042HrCalls.read(files,issues)) {
                    Segment seg = find(intervals,event);
                    boolean loh = seg != null && seg.minor == 0;
                    if (seg == null) uncovered++;
                    events.printRecord(id,event.source(),event.chrom(),event.pos(),event.gene(),event.type(),
                            seg == null ? "NA" : seg.minor,seg == null ? "uncovered" : loh ? "LOH" : "retained");
                    var key = new Group(event.source(),event.gene());
                    grouped.computeIfAbsent(key,k -> new LinkedHashSet<>()).add(event.type() + (loh ? " wLOH" : ""));
                }
                for (String issue : issues) warnings.add("Score row "+ordinal+". "+issue);
                for (Pin pin : pins) pin.check();

                // Collapse distinct types within a tumor, source and gene before excluding BIDEL.
                var germ = new LinkedHashMap<String,String>();
                var som = new LinkedHashMap<String,String>();
                var counts = new ArrayList<GeneCount>();
                var combinedTypes = new LinkedHashMap<Group,String>();
                for (var group : grouped.entrySet()) {
                    Group g = group.getKey();
                    boolean inherited = g.source.equals("germline");
                    String combined = String.join(inherited ? "," : ";",group.getValue());
                    combinedTypes.put(g,combined);
                    boolean inPanel = PANEL.contains(g.gene);
                    boolean show = inPanel && combined.contains("LOH") && !combined.contains("BIDEL");
                    boolean eligible = show && combined.contains("wLOH");
                    if (show) (inherited ? germ : som).put(g.gene,combined);
                    if (high && eligible) counts.add(new GeneCount(g.source,g.gene,classify(combined)));
                }
                String source = counts.stream().anyMatch(c -> c.source.equals("germline"))
                        ? "germline" : counts.isEmpty() ? "NA" : "somatic";
                for (var count : counts) if (count.source.equals(source)) geneCounts.merge(count,1,Integer::sum);
                for (var group : combinedTypes.entrySet()) {
                    Group g = group.getKey();
                    boolean inherited = g.source.equals("germline");
                    String combined = group.getValue();
                    boolean show = (inherited ? germ : som).containsKey(g.gene);
                    boolean counted = show && combined.contains("wLOH") && g.source.equals(source);
                    collapsed.printRecord(id,g.source,g.gene,combined,PANEL.contains(g.gene),show,counted);
                }
                samples.printRecord(id,score.prop,score.pam,high ? "TRUE":"FALSE",category(germ),category(som),source);
            }
        }
        try (var genes = output(dir,"genes.tsv","source","gene","type","tumors");
             var subtype = output(dir,"subtype.tsv","pam50","hrd","tumors")) {
            for (var e : geneCounts.entrySet())
                genes.printRecord(e.getKey().source,e.getKey().gene,e.getKey().type,e.getValue());
            for (var e : subtypes.entrySet())
                subtype.printRecord(e.getKey().pam,e.getKey().high ? "TRUE":"FALSE",e.getValue());
        }
        if (boundary != 0) warnings.add("WARNING. " + boundary + " scores equal 0.20. Figure 2 code excludes "
                + "these from the positive set. Supplementary Figure 7 uses an inclusive cutoff. Confirm the intended panel.");
        if (uncovered != 0) warnings.add("WARNING. " + uncovered + " events lack a matching segment. "
                + "They remain untagged as in the published code. Check chromosome names and coverage before interpretation.");
        if (excluded != 0) warnings.add("WARNING. " + excluded + " NA or Normal samples were excluded "
                + "from subtype.tsv only. Check the subtype denominator.");
        meta.put("hrd_positive",positive);
        meta.put("equal_cutoff",boundary);
        meta.put("uncovered_events",uncovered);
        meta.put("excluded_from_subtypes",excluded);
        scoreFile.check();
        pairFile.check();
    }
}
