/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R005 numeric review from prepared human tumor profiles and reported events. */
final class AmpliconSuiteCli {
    private AmpliconSuiteCli() {}
    private static final String HELP = """
            ampliconsuite review --input profiles.tsv --segments summaries.tsv --out NEW
              Review reported profile measurements, numeric eligibility and paired coverage.
              Use one human study, one scale and anonymized axes. See docs/literature/ampliconsuite.md.
            ampliconsuite cohort --input table1.tsv --out NEW
              R005 Table 1 fields analysis_type, sample_id, amplicon_index, amplicon_classification.
              Preserve #N/A in both event fields for an explicitly reported negative sample.
              No raw data processing, original graph reconstruction or clinical interpretation.
              SKIP3 missing file. FAIL2 invalid data. Inspect WARNINGS.md for unresolved records.
            """;
    private static final String SINGLE = "single timepoint", MULTI = "multi timepoint";
    private static final String MISSING = "#N/A";
    private static final String[] CATEGORIES = {
        "No amp/Invalid","Linear amplification","Trivial cycle","Complex non-cyclic","Complex cyclic"
    };
    private static final String[] MEASUREMENTS = {
        "invalid","linear","trivial","noncyclic","cyclic","rearrangements","complex_content",
        "cyclic_content","above_minimum","foldback","bfb_weight","distal","bfb_ratio","maximum",
        "bfb_has_ec","ec_clusters"
    };

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String operation = args[0];
            check(operation.equals("review") || operation.equals("cohort"),"Choose review or cohort");
            boolean review = operation.equals("review");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    review ? Set.of("input","segments","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("ampliconsuite",operation,options,out,err,(dir,m,w)->{
                var events = input(options,"input");
                m.put("study","R005");
                m.put("input_sha256",events.sha256());
                var samples = new LinkedHashMap<Specimen,Sample>();
                if (review) {
                    var segments = input(options,"segments");
                    m.put("segments_sha256",segments.sha256());
                    m.put("classifier_version","0.4.11");
                    m.put("pipeline_revision","75a862bb9564eb00f16ed2aafceb02ee2060884e");
                    segments(segments.path(),dir,samples,w);
                    segments.check();
                    w.add("The study and commit label say 0.1344.2. PrepareAA.py reports 0.1344.1. "
                            + "Inspect threshold summaries separately from supplied reconstruction evidence.");
                }
                readEvents(events.path(),dir,review,samples,w);
                events.check();
                report(samples,dir,review,w);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ampliconsuite --help.");
            return 2;
        }
    }

    private static void check(boolean ok,String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static String id(CSVRecord row,String col) throws IOException {
        String s = field(row,col);
        check(s.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") && !s.equals("NA"),
                "Check " + col + " at row " + row.getRecordNumber());
        return s;
    }

    private static int count(CSVRecord row,String col) throws IOException {
        String s = field(row,col);
        try {
            int n = Integer.parseInt(s);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {
            // Use a row-specific diagnostic below.
        }
        throw new IOException("Use nonnegative integer " + col + " at row " + row.getRecordNumber());
    }

    private static double amount(CSVRecord row,String col) throws IOException {
        double n = number(field(row,col),col);
        check(n >= 0,"Negative " + col + " at row " + row.getRecordNumber());
        return n;
    }

    private static double fraction(CSVRecord row,String col) throws IOException {
        double n = amount(row,col);
        check(n <= 1,"Expected fraction for " + col + " at row " + row.getRecordNumber());
        return n;
    }

    private record Specimen(String type,String id) {}
    private record Group(String type,String unit) {}
    private record Segment(String axis,int start,int end) {}
    private record PairTotals(int components,long width) {}

    private static Specimen specimen(CSVRecord r) throws IOException {
        String type = field(r,"analysis_type");
        check(SINGLE.equals(type) || MULTI.equals(type),"Use single timepoint or multi timepoint");
        return new Specimen(type,id(r,"sample_id"));
    }

    private static final class Sample {
        Group group;
        String subject;
        PairTotals merged;
        final Set<String> seen = new HashSet<>();
        int eligible, circular, chromosomal, invalid;
        boolean negative;
        String label() {
            if (circular > 0) return "ecDNA";
            if (chromosomal > 0) return "ChrAmp";
            return negative ? "NoAmp" : "unresolved";
        }
    }

    private static PairTotals union(List<Segment> windows) {
        windows.sort(Comparator.comparing(Segment::axis).thenComparingInt(Segment::start));
        String axis = "";
        int end = 0, components = 0;
        long width = 0;
        for (Segment s : windows) {
            if (!s.axis.equals(axis) || s.start > end) {
                components++;
                axis = s.axis;
                end = s.start;
            }
            if (s.end > end) {
                width += s.end - end;
                end = s.end;
            }
        }
        return new PairTotals(components,width);
    }

    private static void segments(Path file,Path dir,Map<Specimen,Sample> samples,List<String> w) throws IOException {
        var windows = new HashMap<Group,List<Segment>>();
        try (var t = open(file,"analysis_type","sample_id","subject","axis","start","end","log2");
             var f = output(dir,"measurements.tsv","row","analysis_type","sample_id","width","copies","eligible")) {
            for (var row : t) {
                Specimen s = specimen(row);
                var x = samples.computeIfAbsent(s,k -> new Sample());
                String subject = id(row,"subject");
                var group = new Group(s.type,s.type.equals(MULTI) ? subject : s.id);
                check(x.subject == null || subject.equals(x.subject),"Conflicting subject for " + s.id);
                x.subject = subject;
                x.group = group;
                List<Segment> region = windows.computeIfAbsent(group,k -> new ArrayList<>());
                int start = count(row,"start"), end = count(row,"end");
                check(end > start,"Expected positive width at row " + row.getRecordNumber());
                double copies = Math.pow(2,number(field(row,"log2"),"log2")+1);
                check(Double.isFinite(copies) && copies > 0,"Copy estimate out of range");
                boolean pass = end-start >= 50000 && copies >= 4.5;
                String axis = id(row,"axis");
                if (pass) {
                    region.add(new Segment(axis,start,end));
                    x.eligible++;
                }
                f.printRecord(row.getRecordNumber(),s.type,s.id,end-start,copies,pass);
            }
        }
        check(!samples.isEmpty(),"Supply measurement rows");
        var sums = new HashMap<Group,PairTotals>();
        windows.forEach((key,list) -> sums.put(key,union(list)));
        var sizes = new HashMap<Group,Integer>();
        for (Sample x : samples.values()) {
            x.merged = sums.get(x.group);
            sizes.merge(x.group,1,Integer::sum);
        }
        long unpaired = sizes.entrySet().stream().filter(e -> e.getKey().type.equals(MULTI)
                && e.getValue() == 1).count();
        if (unpaired > 0) w.add(unpaired + " longitudinal groups have only one specimen. Check the subject roster.");
    }

    private static int largest(double[] w,int... candidates) {
        int best = candidates[0];
        for (int i : candidates) if (w[i] > w[best]) best = i;
        return best;
    }

    private static String profile(double[] w,int rearr,double complex,double cyclic,double above) {
        double signal = w[2]+w[4];
        if ((signal > .12 || complex > 50000) && cyclic > 10000 && above > 5000) return "Cyclic";
        if (w[3]+signal > .3) return CATEGORIES[rearr > 1 && above > 5000 ? 3 : 1];
        if (w[0] > 0 && w[1]/w[0] > .25) return CATEGORIES[rearr >= 5 ? 3 : 1];
        return CATEGORIES[largest(w,0,1,2,3,4)];
    }

    private record Decision(String initial,String after,boolean ec,boolean bfb,int reportedCount,boolean fallback) {
        String event() { return ec ? "ecDNA" : after.equals(CATEGORIES[0]) ? "invalid" : "ChrAmp"; }
    }

    private static Decision classify(CSVRecord row) throws IOException {
        double[] w = new double[5];
        double total = 0;
        for (int i=0; i<w.length; i++) {
            w[i] = amount(row,MEASUREMENTS[i]);
            total += w[i];
        }
        check(Double.isFinite(total),"Combined evidence overflow");
        for (int i=0; i<w.length; i++) w[i] /= Math.max(1,total);
        String initial = profile(w,count(row,"rearrangements"),amount(row,"complex_content"),
                amount(row,"cyclic_content"),amount(row,"above_minimum"));
        double fold = fraction(row,"foldback"), score = fraction(row,"bfb_weight");
        double distal = fraction(row,"distal"), ratio = fraction(row,"bfb_ratio");
        double maximum = amount(row,"maximum");
        boolean evidence = fold >= .25 && score >= .295 && maximum >= 4
                && !(distal > .5 && ratio < .6);
        int includes = count(row,"bfb_has_ec"), clusters = count(row,"ec_clusters");
        check(includes <= 1,"Use 0 or 1 for bfb_has_ec");
        boolean bfb = evidence && !initial.equals(CATEGORIES[0]);
        boolean flagged = bfb ? includes == 1 : initial.equals("Cyclic");
        check(flagged || clusters == 0,"Unexpected cluster count at row " + row.getRecordNumber());
        // The 0.4.11 count is set before the empty-cluster fallback. Emit both values.
        int reported = flagged ? Math.max(1,clusters) : 0;
        boolean fallback = flagged && clusters == 0;
        String after = fallback && !bfb ? CATEGORIES[largest(w,0,1,3)] : initial;
        return new Decision(initial,after,flagged && !fallback,bfb,reported,fallback);
    }

    private static void readEvents(Path path,Path dir,boolean review,Map<Specimen,Sample> samples,List<String> w)
            throws IOException {
        var columns = new ArrayList<>(List.of("analysis_type","sample_id","amplicon_index"));
        if (review) columns.addAll(Arrays.asList(MEASUREMENTS));
        else columns.add("amplicon_classification");
        int rows = 0, fallback = 0;
        try (var t = open(path,columns.toArray(String[]::new));
             var f = output(dir,"events.tsv","analysis_type","sample_id","amplicon_index","classification");
             var details = review ? output(dir,"profiles.tsv","analysis_type","sample_id","amplicon_index",
                     "initial","after","ec","bfb","count_before_fallback","empty_cluster_fallback") : null) {
            for (var row : t) {
                rows++;
                Specimen s = specimen(row);
                check(!review || samples.containsKey(s),"Missing measurements for " + s.id);
                Sample x = samples.computeIfAbsent(s,k -> new Sample());
                String key = field(row,"amplicon_index");
                if (key.equals(MISSING)) {
                    check(!x.negative && x.seen.isEmpty(),"Conflicting or duplicate negative sample " + s.id);
                    for (int i=3; i<columns.size(); i++) check(field(row,columns.get(i)).equals(MISSING),
                            "Use #N/A consistently for an explicitly negative sample");
                    x.negative = true;
                    f.printRecord(s.type,s.id,key,"NoAmp");
                    continue;
                }
                id(row,"amplicon_index");
                check(!x.negative && x.seen.add(key),"Conflicting or duplicate event for " + s.id);
                String label;
                if (review) {
                    Decision d = classify(row);
                    details.printRecord(s.type,s.id,key,d.initial,d.after,d.ec,d.bfb,d.reportedCount,d.fallback);
                    if (d.fallback) fallback++;
                    label = d.event();
                } else {
                    label = field(row,"amplicon_classification");
                    check(label.equals("ecDNA") || label.equals("ChrAmp"),"Check the reported class for " + s.id);
                }
                switch (label) {
                    case "ecDNA" -> x.circular++;
                    case "ChrAmp" -> x.chromosomal++;
                    default -> x.invalid++;
                }
                f.printRecord(s.type,s.id,key,label);
            }
        }
        check(rows > 0,"Supply at least one event or an explicit negative sample");
        if (fallback > 0) w.add(fallback + " profiles lost their ecDNA flag because no clusters were supplied. "
                + "Review the earlier count and final flag separately.");
    }

    private static void report(Map<Specimen,Sample> samples,Path dir,boolean review,List<String> w) throws IOException {
        var groups = new LinkedHashMap<String,int[]>();
        int unresolved = 0, unexpected = 0, invalid = 0;
        try (var f = output(dir,"samples.tsv","analysis_type","sample_id","ecDNA_events","ChrAmp_events",
                "invalid","sample_classification","eligible","merged_components","merged_width")) {
            for (var e : samples.entrySet()) {
                Specimen s = e.getKey();
                Sample x = e.getValue();
                String label = x.label();
                if (label.equals("unresolved")) unresolved++;
                if (review && x.merged.components == 0 && (x.circular+x.chromosomal > 0)) unexpected++;
                invalid += x.invalid;
                f.printRecord(s.type,s.id,x.circular,x.chromosomal,x.invalid,label,
                        review ? x.eligible : "NA", review ? x.merged.components : "NA", review ? x.merged.width : "NA");
                int[] g = groups.computeIfAbsent(s.type,k -> new int[8]);
                g[0]++;
                g[1] += x.circular;
                g[2] += x.chromosomal;
                g[3] += x.invalid;
                g[switch (label) { case "ecDNA" -> 4; case "ChrAmp" -> 5; case "NoAmp" -> 6; default -> 7; }]++;
            }
        }
        try (var f = output(dir,"cohort.tsv","analysis_type","samples","ecDNA_events","ChrAmp_events",
                "invalid","ecDNA","ChrAmp","NoAmp","unresolved")) {
            for (var e : groups.entrySet()) {
                int[] g = e.getValue();
                f.printRecord(e.getKey(),g[0],g[1],g[2],g[3],g[4],g[5],g[6],g[7]);
            }
        }
        if (unresolved > 0) w.add(unresolved + " samples lack valid events or an explicit negative row. Check missing reports.");
        if (invalid > 0) w.add(invalid + " invalid profiles were excluded from the class counts.");
        if (unexpected > 0) w.add(unexpected + " samples have events but no eligible merged measurements. Check the supplied intervals.");
        if (!review) w.add("Counts cover only supplied Table 1 records. Do not infer NoAmp for absent samples.");
    }
}
