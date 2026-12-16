/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Post-classification analysis of observed focal-amplification outcomes. */
final class AmpliconClassifierStudy {
    private AmpliconClassifierStudy() {}
    static final Set<String> JUNCTION_OPTIONS = Set.of("out","counts");
    static final Set<String> LONGITUDINAL_OPTIONS = Set.of("out","input","amplicons","retention","calls");
    static final String HELP = """
            ampliconclassifier junction-enrichment --counts COUNTS.tsv[.gz] --out NEW
              Columns: class,breakpoints,repeat_breakpoints, optional cohort. Pool BFB, Linear and
              Complex-non-cyclic and compare against ecDNA with the two-sided corrected proportion test.
              Other categories remain explicit in classes.tsv and are excluded from both test groups.
            ampliconclassifier longitudinal --input PAIRS.tsv[.gz] [--amplicons ROSTER.tsv[.gz]
              | --retention COUNTS.tsv[.gz]] [--calls STUDY_TABLE.tsv[.gz]] --out NEW
              Pair classes are amplicon_classification_1 and amplicon_classification_2. Optional
              SimScorePvalue is filtered at P < 0.05. Without it the input represents selected pairs.
              Optional count expands aggregated pair frequencies. A roster (amplicon,patient,timepoint,class)
              requires individual Amp1/Amp2 and computes unique same-class retained amplicons at T1/T2.
              Alternatively supply timepoint,class,shared,total. Optional published calls use
              analysis_type,sample_id,amplicon_index,amplicon_classification.
            """;
    private static final List<String> TIMES = List.of("T1","T2");
    private static final List<String> AMPS = List.of("ecDNA","ChrAmp");

    private record Stratum(String cohort, String label) {}
    private record Amp(String patient, String time, String label) {}
    private record Pair(String first, String second) {}
    private static final class Counts {
        long hits, total;
        void add(long h, long t) {
            hits = Math.addExact(hits,h);
            total = Math.addExact(total,t);
        }
    }

    private static String field(CSVRecord r, String k) throws IOException {
        return PhmTables.field(r,k);
    }

    private static long count(CSVRecord r,String k) throws IOException {
        try {
            long n = Long.parseLong(field(r,k));
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a nonnegative integer in " + k + " at row " + r.getRecordNumber());
    }

    private static String label(String raw) {
        return switch (raw) {
            case "Non-ecDNA" -> "ChrAmp";
            case "No amp/Invalid", "#N/A" -> "NoAmp";
            default -> raw;
        };
    }

    private static String time(CSVRecord row) throws IOException {
        String value = field(row,"timepoint");
        if (!TIMES.contains(value)) throw new IOException("Expected T1 or T2 at row " + row.getRecordNumber());
        return value;
    }

    private static String fraction(long h,long n) {
        return n == 0 ? "NA" : Double.toString((double)h/n);
    }

    private static void propertyTest(Path out,String first,Counts a,String second,Counts b,
                                     List<String> warnings) throws IOException {
        Files.createDirectories(out);
        Path pooled = out.resolve("pooled-counts.tsv");
        try (var table = VariantScoreAnalysis.output(out,"pooled-counts.tsv","group","overlap","total")) {
            table.printRecord(first,a.hits,a.total);
            table.printRecord(second,b.hits,b.total);
        }
        if (a.total==0 || b.total==0) {
            warnings.add("Proportion test at " + out.getFileName() + " requires positive denominators for both groups.");
            return;
        }
        var result = AmpliconStudy.proportion(Map.of("counts",pooled.toString()),out);
        if (result.get("warnings") instanceof List<?> messages) {
            for (Object m:messages) warnings.add(Objects.toString(m));
        }
    }

    static void junctions(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Map<Stratum,Counts> classes = new LinkedHashMap<>();
        Counts circle = new Counts(), other = new Counts(), excluded = new Counts();
        try (var table = PhmTables.open(AmpliconArchitectCli.file(opts,"counts"),"class","repeat_breakpoints","breakpoints")) {
            for (CSVRecord r:table) {
                String cohort = r.isMapped("cohort") ? field(r,"cohort") : "ALL";
                String cls = field(r,"class");
                long h = count(r,"repeat_breakpoints"), n = count(r,"breakpoints");
                if (h>n) throw new IOException("More repeat overlaps than breakpoints at row " + r.getRecordNumber());
                classes.computeIfAbsent(new Stratum(cohort,cls),k->new Counts()).add(h,n);
                Counts target = switch (cls) {
                    case "ecDNA" -> circle;
                    case "Linear","Linear amplification","BFB","Complex-non-cyclic","Complex non-cyclic" -> other;
                    default -> excluded;
                };
                target.add(h,n);
            }
        }
        if (classes.isEmpty()) throw new IOException("No breakpoint-count rows.");
        try (var table = VariantScoreAnalysis.output(out,"classes.tsv","cohort","class","repeat_breakpoints","breakpoints","fraction")) {
            for (var entry:classes.entrySet()) {
                Counts c=entry.getValue();
                table.printRecord(entry.getKey().cohort,entry.getKey().label,c.hits,c.total,fraction(c.hits,c.total));
            }
        }
        propertyTest(out,"ecDNA",circle,"non-ecDNA",other,warnings);
        manifest.put("excluded_breakpoints",excluded.total);
        manifest.put("excluded_repeat_breakpoints",excluded.hits);
    }

    private static Map<String,Amp> roster(Path path) throws IOException {
        Map<String,Amp> all = new LinkedHashMap<>();
        try (var table = PhmTables.open(path,"amplicon","patient","timepoint","class")) {
            for (CSVRecord r:table) {
                String id=field(r,"amplicon");
                if (all.putIfAbsent(id,new Amp(field(r,"patient"),time(r),label(field(r,"class"))))!=null)
                    throw new IOException("Duplicate roster amplicon " + id);
            }
        }
        if (all.isEmpty()) throw new IOException("Empty amplicon roster.");
        return all;
    }

    private static Map<Stratum,Counts> supplied(Path path) throws IOException {
        Map<Stratum,Counts> result = new HashMap<>();
        try (var table = PhmTables.open(path,"timepoint","class","shared","total")) {
            for (CSVRecord r:table) {
                Stratum key = new Stratum(time(r),label(field(r,"class")));
                long shared=count(r,"shared"), total=count(r,"total");
                if (!AMPS.contains(key.label) || shared>total || result.containsKey(key))
                    throw new IOException("Invalid or duplicate retention category at row " + r.getRecordNumber());
                Counts c=new Counts(); c.add(shared,total); result.put(key,c);
            }
        }
        if (result.size()!=4) throw new IOException("Supply both ecDNA and ChrAmp counts at both T1 and T2.");
        return result;
    }

    private static void retention(Path out,Map<Stratum,Counts> data,List<String> warnings) throws IOException {
        try (var table=VariantScoreAnalysis.output(out,"retention.tsv","timepoint","class","shared","total","fraction");
             var effect=VariantScoreAnalysis.output(out,"retention-effects.tsv","timepoint","odds_ratio_ecDNA_vs_ChrAmp")) {
            for (String t:TIMES) {
                for (String cls:AMPS) {
                    Counts c = data.computeIfAbsent(new Stratum(t,cls),k->new Counts());
                    table.printRecord(t,cls,c.hits,c.total,fraction(c.hits,c.total));
                }
                Counts a=data.get(new Stratum(t,"ecDNA")),b=data.get(new Stratum(t,"ChrAmp"));
                double numerator=(double)a.hits*(b.total-b.hits);
                double denominator=(double)b.hits*(a.total-a.hits);
                effect.printRecord(t,numerator==0 && denominator==0 ? "NA" : Double.toString(numerator/denominator));
                propertyTest(out.resolve(t),"ecDNA",a,"ChrAmp",b,warnings);
            }
        }
    }

    private static void calls(Path input,Path out) throws IOException {
        Map<Stratum,Set<String>> samples=new LinkedHashMap<>();
        Map<Stratum,Long> rows=new LinkedHashMap<>();
        Set<List<String>> seen=new HashSet<>();
        try(var table=PhmTables.open(input,"analysis_type","sample_id","amplicon_index","amplicon_classification")) {
            for(CSVRecord r:table) {
                String type=field(r,"analysis_type"),sample=field(r,"sample_id"),amp=field(r,"amplicon_index");
                String cls=label(field(r,"amplicon_classification"));
                if (!AMPS.contains(cls) && !cls.equals("NoAmp")) throw new IOException("Unrecognized published amplicon class: "+cls);
                if (!seen.add(List.of(type,sample,amp))) throw new IOException("Duplicate published sample and amplicon key: "+sample+" "+amp);
                samples.computeIfAbsent(new Stratum(type,sample),k->new HashSet<>()).add(cls);
                rows.merge(new Stratum(type,cls),1L,Math::addExact);
            }
        }
        Map<Stratum,Long> counts=new LinkedHashMap<>();
        for(var entry:samples.entrySet()) {
            Set<String> types=entry.getValue();
            if(types.contains("NoAmp") && types.size()>1) throw new IOException("NoAmp placeholder conflicts with an observed amplicon.");
            String cls=types.contains("ecDNA") ? "ecDNA" : types.iterator().next();
            counts.merge(new Stratum(entry.getKey().cohort,cls),1L,Math::addExact);
        }
        try(var table=VariantScoreAnalysis.output(out,"calls.tsv","analysis_type","class","input_rows","samples")) {
            Set<Stratum> keys=new LinkedHashSet<>(rows.keySet());keys.addAll(counts.keySet());
            for(Stratum k:keys) table.printRecord(k.cohort,k.label,rows.getOrDefault(k,0L),counts.getOrDefault(k,0L));
        }
    }

    static void longitudinal(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        if(opts.containsKey("amplicons") && opts.containsKey("retention")) throw new IOException("Choose --amplicons or --retention.");
        boolean useRoster=opts.containsKey("amplicons");
        Map<String,Amp> all=useRoster ? roster(AmpliconArchitectCli.file(opts,"amplicons")) : Map.of();
        Map<Pair,Long> transitions=new LinkedHashMap<>();
        Map<String,Long> totals=new HashMap<>();
        Set<String> retained=new HashSet<>();
        Set<Pair> observed=new HashSet<>();
        long accepted=0,rejected=0;
        try(var table=PhmTables.open(AmpliconArchitectCli.file(opts,"input"),"amplicon_classification_1","amplicon_classification_2")) {
            var headers=table.getHeaderMap();
            boolean scored=headers.containsKey("SimScorePvalue");
            if(useRoster && (!headers.containsKey("Amp1") || !headers.containsKey("Amp2") || headers.containsKey("count")))
                throw new IOException("A roster requires individual Amp1/Amp2 rows without count.");
            manifest.put("pair_selection",scored ? "SimScorePvalue < 0.05" : "input already selected");
            for(CSVRecord r:table) {
                String left=label(field(r,"amplicon_classification_1")),right=label(field(r,"amplicon_classification_2"));
                long n=r.isMapped("count") ? count(r,"count") : 1L;
                String a="",b="";
                if(useRoster) {
                    a=field(r,"Amp1"); b=field(r,"Amp2");
                    Amp x=all.get(a),y=all.get(b);
                    if(x==null || y==null || !x.patient.equals(y.patient) || !x.time.equals("T1") || !y.time.equals("T2")
                            || !x.label.equals(left) || !y.label.equals(right) || !observed.add(new Pair(a,b)))
                        throw new IOException("Invalid, duplicate, reversed or mismatched roster pair at row "+r.getRecordNumber());
                }
                if(scored) {
                    double p=PhmTables.number(r,"SimScorePvalue");
                    if(p<0 || p>1) throw new IOException("Probability outside [0,1] at row "+r.getRecordNumber());
                    if(p>=0.05) { rejected=Math.addExact(rejected,n);continue; }
                }
                accepted=Math.addExact(accepted,n);
                totals.merge(left,n,Math::addExact);
                transitions.merge(new Pair(left,right),n,Math::addExact);
                if(useRoster && left.equals(right) && AMPS.contains(left)) {retained.add(a);retained.add(b);}
            }
        }
        try(var table=VariantScoreAnalysis.output(out,"transitions.tsv","class_T1","class_T2","pairs","all_pairs_from_T1_class","fraction")) {
            for(var entry:transitions.entrySet()) {
                Pair k=entry.getKey();long denominator=totals.get(k.first);
                table.printRecord(k.first,k.second,entry.getValue(),denominator,fraction(entry.getValue(),denominator));
            }
        }
        if(useRoster) {
            Map<Stratum,Counts> data=new HashMap<>(); long unclassified=0;
            for(var entry:all.entrySet()) {
                Amp a=entry.getValue();
                if(AMPS.contains(a.label)) data.computeIfAbsent(new Stratum(a.time,a.label),k->new Counts()).add(retained.contains(entry.getKey())?1:0,1);
                else unclassified++;
            }
            manifest.put("roster_amplicons_outside_ecDNA_and_ChrAmp",unclassified);
            retention(out,data,warnings);
        } else if(opts.containsKey("retention")) retention(out,supplied(AmpliconArchitectCli.file(opts,"retention")),warnings);
        if(opts.containsKey("calls")) calls(AmpliconArchitectCli.file(opts,"calls"),out);
        manifest.put("selected_pairs",accepted);
        manifest.put("excluded_by_p",rejected);
    }
}
