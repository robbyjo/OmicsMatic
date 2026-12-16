/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Path;
import java.util.*;

/** Copy-number weighted decomposition entropy in AmpliconClassifier 0.4.11 and 0.4.13. */
final class AmpliconComplexity {
    static final Set<String> OPTIONS = Set.of("cycles","graph","features","low-complexity","no-lc-filter","add-chr-tag","entropy-version","out");
    static final String HELP = """
            ampliconclassifier complexity --cycles CYCLES.txt[.gz] --graph GRAPH.txt[.gz] --out NEW
              Accept classifier-corrected cycles, or raw AA cycles with --low-complexity BED or --no-lc-filter true.
              Use graph and cycles from the same human tumor reconstruction and genome build.
              Optional --features TSV (feature, cycle, role): include or exclude cycle IDs; use . and empty for an empty feature.
              --entropy-version 0.4.11 (default) or 0.4.13 selects the source revision for the last retained path.
              Reports whole-amplicon and selected-feature entropy. --add-chr-tag true normalizes chromosome names.
            """;
    private AmpliconComplexity() {}

    private record Segment(String chromosome, long start, long end) {}
    private record Walk(int id, List<Segment> segments, double weight) {}
    private record GraphRow(Segment span, double weight) {}
    private record Feature(Set<Integer> included, Set<Integer> excluded) {
        Feature() { this(new HashSet<>(), new HashSet<>()); }
    }
    private record Scores(double total, double decomposition, double segmentEntropy, int graphSegments, double graphWeight) {}

    /** Disjoint closed intervals. Half-open source queries are converted at their boundaries. */
    private static final class Regions {
        private final Map<String,TreeMap<Long,Long>> byChromosome = new HashMap<>();
        void add(String chr,long start,long end) {
            if (end < start) return;
            var intervals = byChromosome.computeIfAbsent(chr, key -> new TreeMap<>());
            var left = intervals.floorEntry(start);
            if (left != null && left.getValue() >= start) {
                start = left.getKey();
                end = Math.max(end,left.getValue());
                intervals.remove(start);
            }
            var right = intervals.ceilingEntry(start);
            while (right != null && right.getKey() <= end) {
                end = Math.max(end,right.getValue());
                intervals.remove(right.getKey());
                right = intervals.ceilingEntry(start);
            }
            intervals.put(start,end);
        }
        boolean hits(String chr,long start,long end) {
            var intervals = byChromosome.get(chr);
            if (intervals == null || end < start) return false;
            var last = intervals.floorEntry(end);
            return last != null && last.getValue() >= start;
        }
    }

    private static String chromosome(String text,boolean add) {
        return add && !text.startsWith("chr") ? "chr"+text : text;
    }
    private static long coordinate(String text) throws IOException {
        try {
            long n = Long.parseLong(text);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Invalid nonnegative coordinate " + text);
    }
    private static double amount(String text,String field) throws IOException {
        double n = PhmTables.number(text,field);
        if (n < 0) throw new IOException("Negative " + field + ": " + text);
        return n;
    }
    private static Segment segment(String chr,long start,long end) throws IOException {
        if (end < start) throw new IOException("Reversed segment " + chr + " " + start + " " + end);
        return new Segment(chr,start,end);
    }
    private static long position(String endpoint) throws IOException {
        int k=endpoint.lastIndexOf(':');
        if (k <= 0 || endpoint.length()<k+3 || "+-".indexOf(endpoint.charAt(endpoint.length()-1))<0)
            throw new IOException("Expected chromosome:position with orientation, found " + endpoint);
        return coordinate(endpoint.substring(k+1,endpoint.length()-1));
    }
    private static List<GraphRow> graph(Path path,boolean addChr) throws IOException {
        var rows=new ArrayList<GraphRow>();
        try (var input=FollowupSupport.textReader(path)) {
            for (String line; (line=input.readLine())!=null;) {
                if (line.startsWith("BreakpointEdge")) break;
                if (!line.startsWith("sequence")) continue;
                String[] f=line.strip().split("\\s+");
                if (f.length<6) throw new IOException("Sequence record needs endpoints, copy number, coverage and length");
                long a=position(f[1]), b=position(f[2]);
                String chr=f[1].substring(0,f[1].lastIndexOf(':'));
                if (!chr.equals(f[2].substring(0,f[2].lastIndexOf(':')))) throw new IOException("Sequence edge crosses chromosomes");
                rows.add(new GraphRow(segment(chromosome(chr,addChr),a,b),amount(f[5],"graph length")/1000.0*amount(f[3],"graph copy number")));
            }
        }
        if (rows.isEmpty()) throw new IOException("No sequence edges before the graph breakpoint header");
        return rows;
    }

    private static Regions mask(Path file) throws IOException {
        var mask = new Regions();
        try (var in=FollowupSupport.textReader(file)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                var f=line.strip().split("\\s+");
                if (f.length<3) throw new IOException("Expected BED chromosome, start and end");
                long start=coordinate(f[1]), end=coordinate(f[2]);
                if (end < start) throw new IOException("Reversed BED interval " + line);
                if (end-start > 7500) mask.add(f[0],start,end-1);
            }
        }
        return mask;
    }
    private static List<Walk> walks(Path path, Regions mask, boolean unfiltered, boolean addChr,
                                    Map<String,Object> manifest,List<String> warnings) throws IOException {
        var segments=new HashMap<Integer,Segment>();
        var seenIds=new HashSet<Integer>();
        var seenRawPaths=new HashSet<String>();
        var result=new ArrayList<Walk>();
        int dropped=0, duplicates=0, trimmed=0;
        Boolean annotated=null;
        try (var in=FollowupSupport.textReader(path)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.startsWith("Segment")) {
                    var f=line.strip().split("\\s+");
                    if (f.length<5) throw new IOException("Invalid cycle segment: " + line);
                    int id=PhmTables.positive(f[1],"segment ID");
                    if (segments.putIfAbsent(id,segment(chromosome(f[2],addChr),coordinate(f[3]),coordinate(f[4])))!=null)
                        throw new IOException("Duplicate segment ID " + id);
                } else if (line.startsWith("Cycle=")) {
                    var fields=new HashMap<String,String>();
                    for (String entry:line.strip().split(";")) {
                        int eq=entry.indexOf('=');
                        if (eq<1 || fields.putIfAbsent(entry.substring(0,eq),entry.substring(eq+1))!=null)
                            throw new IOException("Malformed or duplicate cycle field " + entry);
                    }
                    int id=PhmTables.positive(fields.getOrDefault("Cycle",""),"cycle ID");
                    if (!seenIds.add(id)) throw new IOException("Duplicate cycle ID " + id);
                    boolean corrected=fields.containsKey("CycleClass");
                    if (annotated!=null && corrected!=annotated) throw new IOException("Mixed raw and annotated cycles");
                    annotated=corrected;
                    if (!corrected && mask==null && !unfiltered)
                        throw new VariantScoreAnalysis.Unavailable("Provide the build-matched --low-complexity BED for raw cycles, or explicitly select --no-lc-filter true");
                    if (corrected && mask!=null)
                        throw new IOException("Annotated cycles are already filtered. Use raw cycles with --low-complexity");
                    String copies=fields.getOrDefault("Copy_count","");
                    double cn=amount(copies,"cycle copy number");
                    String pathText=fields.getOrDefault("Segments","");
                    String[] tokens=pathText.split(",",-1);
                    var steps=new ArrayList<Segment>();
                    boolean discard=false;
                    long length=0;
                    for (int i=0;i<tokens.length;i++) {
                        String token=tokens[i];
                        if (!token.matches("[0-9]+[+-]")) throw new IOException("Invalid oriented segment " + token);
                        int segId=Integer.parseInt(token.substring(0,token.length()-1));
                        if (segId==0) continue;
                        Segment seg=segments.get(segId);
                        if (seg==null) throw new IOException("Cycle " + id + " references absent segment " + segId);
                        if (!corrected && mask!=null && mask.hits(seg.chromosome(),seg.start(),seg.end()-1)) {
                            boolean open=tokens[0].equals("0+") || tokens[0].equals("0-");
                            if (open && tokens.length>3 && (i==1 || i==tokens.length-2)) {
                                trimmed++;
                                continue;
                            }
                            discard=true;
                            break;
                        }
                        steps.add(seg);
                        length=Math.addExact(length,seg.end()-seg.start());
                    }
                    if (discard) { dropped++; continue; }
                    if (!corrected && !seenRawPaths.add(pathText+","+copies)) { duplicates++; continue; }
                    result.add(new Walk(id,steps,(length/1000.0)*cn));
                }
            }
        }
        if (segments.isEmpty()) throw new IOException("No Segment records in the cycles file");
        if (result.isEmpty()) warnings.add("No retained cycles. The supplied reconstruction gives no positive graph weight.");
        manifest.put("input_cycle_records",seenIds.size());
        manifest.put("retained_cycles",result.size());
        manifest.put("masked_cycles",dropped);
        manifest.put("masked_terminal_steps_encountered",trimmed);
        manifest.put("duplicate_raw_paths_removed",duplicates);
        manifest.put("annotated_cycle_input",Boolean.TRUE.equals(annotated));
        return result;
    }

    private static Map<String,Feature> features(List<Walk> walks, Path table) throws IOException {
        var features=new LinkedHashMap<String,Feature>();
        Feature whole=new Feature();
        for (Walk walk:walks) whole.included().add(walk.id());
        features.put("whole_amplicon",whole);
        if (table==null) return features;
        var emptyFeatures=new HashSet<String>();
        try (var records=PhmTables.open(table,"feature","cycle","role")) {
            for (var row:records) {
                String name=PhmTables.field(row,"feature");
                if (name.equals("whole_amplicon")) throw new IOException("whole_amplicon is reserved for all retained cycles");
                String role=PhmTables.field(row,"role");
                if (role.equals("empty")) {
                    if (!row.get("cycle").equals(".") || features.putIfAbsent(name,new Feature())!=null)
                        throw new IOException("Use exactly one empty row with cycle . for " + name);
                    emptyFeatures.add(name);
                    continue;
                }
                if (emptyFeatures.contains(name)) throw new IOException("Cannot assign cycles to empty feature " + name);
                int id=PhmTables.positive(PhmTables.field(row,"cycle"),"feature cycle ID");
                if (!whole.included().contains(id)) throw new IOException("Feature specifies absent or filtered cycle " + id);
                var feature=features.computeIfAbsent(name,key->new Feature());
                var target=switch (role) {
                    case "include" -> feature.included();
                    case "exclude" -> feature.excluded();
                    default -> throw new IOException("Expected role include or exclude");
                };
                if (!target.add(id)) throw new IOException("Duplicate feature, cycle and role: " + name + " " + id);
            }
        }
        for (var entry:features.entrySet()) {
            if (entry.getValue().included().isEmpty() && entry.getValue()!=whole && !emptyFeatures.contains(entry.getKey()))
                throw new IOException("No included cycles for " + entry.getKey());
        }
        return features;
    }

    private static Scores score(Feature feature,List<GraphRow> graph,List<Walk> walks,boolean includeFinalPath) {
        var regions=new Regions();
        for (Walk walk:walks) {
            if (feature.included().contains(walk.id())) {
                for (Segment seg:walk.segments()) regions.add(seg.chromosome(),seg.start(),seg.end());
            }
        }
        double graphWeight=0;
        int n=0;
        for (GraphRow row:graph) {
            Segment s=row.span();
            if (regions.hits(s.chromosome(),s.start(),s.end())) {
                graphWeight+=row.weight();
                n++;
            }
        }
        double cumulative=0, last=0, entropy=0;
        if (graphWeight>0) {
            for (Walk walk:walks) {
                if (cumulative+last>=0.8) break;
                if (!feature.included().contains(walk.id()) || feature.excluded().contains(walk.id())) continue;
                // Original cycle overlaps use [start,end), after constructing the region with an inclusive end.
                boolean hits=walk.segments().stream().anyMatch(s -> regions.hits(s.chromosome(),s.start(),s.end()-1));
                if (!hits) continue;
                cumulative+=last;
                if (last>0) entropy-=last*Math.log(last);
                last=walk.weight()/graphWeight;
            }
            // Both revisions count the last path toward coverage. 0.4.13 also includes its entropy term.
            if (includeFinalPath && last>0) entropy-=last*Math.log(last);
            double covered=new BigDecimal(cumulative+last).setScale(5,RoundingMode.HALF_EVEN).doubleValue();
            double residual=1-covered;
            if (residual>0) entropy-=residual*Math.log(residual);
        }
        double segmentEntropy=n==0 ? 0 : -Math.log(1.0/n);
        return new Scores(entropy+segmentEntropy,entropy,segmentEntropy,n,graphWeight);
    }

    static void run(Map<String,String> options,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String version=options.getOrDefault("entropy-version","0.4.11");
        if (!version.equals("0.4.11") && !version.equals("0.4.13"))
            throw new IOException("Choose --entropy-version 0.4.11 or 0.4.13");
        boolean includeFinalPath=version.equals("0.4.13");
        var graphInput=PhmTables.input(options,"graph");
        var cyclesInput=PhmTables.input(options,"cycles");
        var maskInput=options.containsKey("low-complexity") ? PhmTables.input(options,"low-complexity") : null;
        var featureInput=options.containsKey("features") ? PhmTables.input(options,"features") : null;
        boolean unfiltered=PhmTables.flag(options,"no-lc-filter",false);
        boolean addChr=PhmTables.flag(options,"add-chr-tag",false);
        if (maskInput!=null && unfiltered) throw new IOException("Choose one low-complexity filter setting");
        var graph=graph(graphInput.path(),addChr);
        var walks=walks(cyclesInput.path(),maskInput==null ? null : mask(maskInput.path()),unfiltered,addChr,manifest,warnings);
        var features=features(walks,featureInput==null ? null : featureInput.path());
        try (var output=VariantScoreAnalysis.output(out,"complexity.tsv","feature","total_feature_entropy","decomp_entropy",
                "Amp_nseg_entropy","graph_segments","graph_weight_kb_cn")) {
            for (var e:features.entrySet()) {
                var s=score(e.getValue(),graph,walks,includeFinalPath);
                if (!Double.isFinite(s.total()) || !Double.isFinite(s.graphWeight())) throw new IOException("Nonfinite complexity for " + e.getKey());
                if (s.graphWeight()<=0) warnings.add("Nonpositive total graph weight for " + e.getKey()
                        + ". Inspect the genome build, chromosome labels and overlapping sequence records.");
                output.printRecord(e.getKey(),s.total(),s.decomposition(),s.segmentEntropy(),s.graphSegments(),s.graphWeight());
            }
        }
        manifest.put("release",version);
        manifest.put("graph_sha256",graphInput.sha256());
        manifest.put("cycles_sha256",cyclesInput.sha256());
        manifest.put("feature_count",features.size());
        if (maskInput!=null) { manifest.put("mask_sha256",maskInput.sha256()); maskInput.check(); }
        if (featureInput!=null) { manifest.put("features_sha256",featureInput.sha256()); featureInput.check(); }
        graphInput.check();
        cyclesInput.check();
    }
}
