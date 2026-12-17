/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R019. Retrospective arithmetic on existing human cohort evidence, with opaque identifiers. */
final class BloodEnsembleCli {
    private BloodEnsembleCli() {}

    private static final String HELP="""
            blood-ensemble review --input evidence.tsv[.gz] --out NEW [--pon-p 2.114164905e-6]
            blood-ensemble bins --input summaries.tsv[.gz] --out NEW
            blood-ensemble growth --input paired.tsv[.gz] --out NEW
              review audits supplied ArCH v2.2.0 caller summaries through cohort recurrence.
              bins takes id, group_id, stage, average_AF. growth takes id, preVAF, postVAF,
              change_in_days. Fractions are on [0,1]. Use NA for unavailable measurements.
              No calling or driver classification. SKIP3 missing input, FAIL2 invalid data.
              See docs/literature/blood-ensemble.md for the full schema and limits.
            """;
    private static final List<String> CALLERS=List.of("Mutect","Lofreq","Vardict");
    private static final List<String> SUPPLIED=List.of("long_indel_pass","bcbio_pass","di_tri_vard_pass","long100_indel_pass");
    private static final List<String> FALSE_POSITIVE=List.of("DETP20","MMQS100","MMQSD50","NRC","PB10","RLD25");
    private static final double POST_P=2.1e-6;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            check(Set.of("review","bins","growth").contains(op),"Choose review, bins or growth");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),op.equals("review")
                    ? Set.of("input","out","pon-p") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("blood-ensemble",op,opt,out,err,(dir,m,w)->{
                Pin pin=input(opt,"input");
                m.put("input_sha256",pin.sha256());
                m.put("study","R019");
                var summary=new LinkedHashMap<String,Integer>();
                summary.put("rows",0);
                switch (op) {
                    case "review" -> {
                        double limit=FollowupSupport.number(opt,"pon-p",2.114164905e-6);
                        check(limit>0 && limit<=1,"Supply --pon-p in (0,1]");
                        m.put("combine_pon_p",limit);
                        m.put("post_pon_p",POST_P);
                        review(pin.path(),dir,summary,w,limit);
                    }
                    case "bins" -> bins(pin.path(),dir,summary,w);
                    case "growth" -> growth(pin.path(),dir,summary,w);
                    default -> throw new IllegalStateException();
                }
                check(summary.get("rows")>0,"Supply at least one data row");
                try (var outTable=output(dir,"summary.tsv","metric","count")) {
                    for (var entry:summary.entrySet()) outTable.printRecord(entry.getKey(),entry.getValue());
                }
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See blood-ensemble --help.");
            return 2;
        }
    }

    private static void check(boolean valid,String message) {
        if (!valid) throw new IllegalArgumentException(message);
    }

    private static void add(Map<String,Integer> counts,String key,boolean hit) {
        counts.merge(key,hit ? 1 : 0,Math::addExact);
    }

    private static String id(CSVRecord r,String key) throws IOException {
        String s=field(r,key);
        check(!s.equals("NA") && !s.equals(".") && s.strip().equals(s),"Supply a nonmissing "+key+" at row "+r.getRecordNumber());
        return s;
    }

    private static boolean flag(CSVRecord r,String key) throws IOException {
        return switch (field(r,key).toLowerCase(Locale.ROOT)) {
            case "true","1" -> true;
            case "false","0" -> false;
            default -> throw new IOException("Expected 0 or 1 for "+key+" at row "+r.getRecordNumber());
        };
    }

    private static double fraction(CSVRecord r,String key) throws IOException {
        String s=field(r,key);
        if (s.equals("NA")) return Double.NaN;
        double v=number(s,key);
        check(v>=0 && v<=1,key+" must be a fraction at row "+r.getRecordNumber());
        return v;
    }

    private static int count(CSVRecord r,String key,boolean allowMissing) throws IOException {
        String s=field(r,key);
        if (allowMissing && s.equals("NA")) return -1;
        try {
            int n=Integer.parseInt(s);
            if (n>=0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected nonnegative integer for "+key+" at row "+r.getRecordNumber());
    }

    private static Object display(double value) {
        if (Double.isNaN(value)) return "NA";
        if (Double.isInfinite(value)) return "Inf";
        return value;
    }

    static String[] reviewHeader() {
        var keys=new ArrayList<>(List.of("subject_id","sample_id","event_id","PONvafmean","PONvafstd",
                "ch_pd","synonymous","n.HGVSc","CosmicCount","recurrence_exception"));
        keys.addAll(SUPPLIED);
        for (String key:FALSE_POSITIVE) keys.add("FP_Filter_"+key);
        keys.add("FP_Filter_MVC4");
        keys.add("FP_Filter_SB1");
        for (String caller:CALLERS) {
            for (String key:List.of("status","gt_AF","gt_AD_alt","AltFwd","AltRev","pon_pvalue"))
                keys.add(key+"_"+caller);
        }
        return keys.toArray(String[]::new);
    }

    private static final class Entry {
        final String subject,sample,event;
        final List<String> callers=new ArrayList<>(), failures=new ArrayList<>();
        final double af,ad,z,maxP;
        final boolean balanced,minAlt,exception;
        final int passing,observedP,bb,cosmic;
        Group group;

        Entry(CSVRecord row,double limit) throws IOException {
            subject=id(row,"subject_id");
            sample=id(row,"sample_id");
            event=id(row,"event_id");
            exception=flag(row,"recurrence_exception");
            bb=count(row,"n.HGVSc",true);
            cosmic=count(row,"CosmicCount",true);
            int pass=0, observed=0;
            double vaf=0, depth=0, largest=0;
            boolean balance=false, support=false;
            for (var caller:CALLERS) {
                String suffix="_"+caller;
                String status=field(row,"status"+suffix);
                double f=fraction(row,"gt_AF"+suffix), p=fraction(row,"pon_pvalue"+suffix);
                int d=count(row,"gt_AD_alt"+suffix,true), a=count(row,"AltFwd"+suffix,true),
                        b=count(row,"AltRev"+suffix,true);
                if (status.equals("NA")) {
                    check(Double.isNaN(f) && Double.isNaN(p) && d<0 && a<0 && b<0,
                            "Use all NA for an absent "+caller+" at row "+row.getRecordNumber());
                    continue;
                }
                check(status.equals("PASS") || status.equals("FILTERED"),"Use PASS, FILTERED or NA for "+caller);
                check(Double.isFinite(f) && d>=0 && a>=0 && b>=0,"Incomplete "+caller+" summary at row "+row.getRecordNumber());
                callers.add(caller);
                if (status.equals("PASS")) pass++;
                if (!Double.isNaN(p)) {
                    observed++;
                    largest=Math.max(largest,p);
                }
                vaf+=f;
                depth+=d;
                // These are independent ORs across callers, not one combined criterion.
                long total=(long)a+b;
                balance|=total>0 && 10L*a>=total && 10L*b>=total;
                support|=d>=5 && a>0 && b>0;
            }
            check(!callers.isEmpty(),"No supplied caller evidence at row "+row.getRecordNumber());
            af=vaf/callers.size();
            ad=depth/callers.size();
            passing=pass;
            balanced=balance;
            minAlt=support;
            observedP=observed;
            maxP=observed==0 ? Double.NaN : largest;
            double baseline=number(field(row,"PONvafmean"),"PONvafmean");
            double sd=number(field(row,"PONvafstd"),"PONvafstd");
            check(baseline>=0 && baseline<=1 && sd>=0,"Check panel mean and SD at row "+row.getRecordNumber());
            z=Math.abs(af-baseline)/sd;
            fail(!(maxP<=limit),"combine_pon");
            fail(af<0.001,"average_AF");
            fail(!(z>=1.96),"panel_z");
            for (String key:SUPPLIED) fail(!flag(row,key),key);
            fail(!(maxP<=POST_P),"post_pon");
            for (String key:FALSE_POSITIVE) fail(flag(row,"FP_Filter_"+key),key);
            fail(flag(row,"FP_Filter_MVC4") && ad>5,"MVC4");
            fail(flag(row,"FP_Filter_SB1") && ad>10,"SB1");
            fail(count(row,"ch_pd",false)<1,"annotation");
            fail(passing==0,"no_PASS");
            fail(callers.equals(List.of("Mutect")) && af<0.01,"mutect_only_low");
            fail(flag(row,"synonymous"),"synonymous");
            fail(!balanced,"strand_balance");
            fail(!minAlt,"minimum_support");
        }

        void fail(boolean condition,String name) {
            if (condition) failures.add(name);
        }

        void screenMedian() {
            if (group.median>=0.35 && group.subjects.size()>1 && bb<=0 && cosmic<=0)
                failures.add(bb<0 || cosmic<0 ? "median_support_unknown" : "high_median_unreported");
        }

        void screenRecurrence(int high,int moderate) {
            int n=group.subjects.size();
            fail(n>=high && !(exception && af>=0.05),"recurrent");
            if (n>moderate && bb<=25 && cosmic<=50)
                failures.add(bb<0 || cosmic<0 ? "recurrence_support_unknown" : "limited_support");
        }
    }

    private static final class Group {
        final Set<String> subjects=new HashSet<>();
        final List<Double> values=new ArrayList<>();
        double median;
        void add(Entry row) {
            subjects.add(row.subject);
            values.add(row.af);
        }
        void finish() {
            Collections.sort(values);
            int n=values.size();
            median=(values.get(n/2)+values.get((n-1)/2))/2;
        }
    }

    private static void review(Path path,Path directory,Map<String,Integer> summary,List<String> warnings,
            double limit) throws IOException {
        var entries=new ArrayList<Entry>();
        var owners=new HashMap<String,String>();
        var unique=new HashSet<List<String>>();
        var groups=new HashMap<String,Group>();
        try (var table=open(path,reviewHeader())) {
            for (var row:table) {
                Entry entry=new Entry(row,limit);
                check(unique.add(List.of(entry.sample,entry.event)),"Duplicate sample and event at row "+row.getRecordNumber());
                String previous=owners.putIfAbsent(entry.sample,entry.subject);
                check(previous==null || previous.equals(entry.subject),"A sample cannot have multiple subjects");
                add(summary,"rows",true);
                add(summary,"no_panel_p",entry.observedP==0);
                add(summary,"partial_panel_p",entry.observedP>0 && entry.observedP<entry.callers.size());
                add(summary,"nonfinite_z",!Double.isFinite(entry.z));
                add(summary,"before_grouping",entry.failures.isEmpty());
                if (entry.failures.isEmpty()) {
                    entry.group=groups.computeIfAbsent(entry.event,key->new Group());
                    entry.group.add(entry);
                }
                entries.add(entry);
            }
        }
        groups.values().forEach(Group::finish);
        var subjects=new HashSet<String>();
        for (var entry:entries) {
            if (entry.group==null) continue;
            entry.screenMedian();
            if (entry.failures.isEmpty()) subjects.add(entry.subject);
        }
        int high=Math.max((int)Math.ceil(subjects.size()*0.06),5);
        int moderate=Math.max((int)Math.ceil(subjects.size()*0.03),2);
        summary.put("subjects_after_median",subjects.size());
        summary.put("recurrent_threshold",high);
        summary.put("support_threshold",moderate);
        try (var result=output(directory,"review.tsv","subject_id","sample_id","event_id","callers","passing_callers",
                "average_AF","average_AD","observed_panel_p","max_panel_p","panel_z","pass_strand_bias",
                "pass_min_alt_count","subjects_per_event","median_AF","numeric_review","first_exclusion","reasons")) {
            for (var e:entries) {
                add(summary,"after_median",e.failures.isEmpty());
                if (e.failures.isEmpty()) e.screenRecurrence(high,moderate);
                boolean ok=e.failures.isEmpty();
                add(summary,"after_recurrence",ok);
                add(summary,"support_unknown",e.failures.stream().anyMatch(s->s.endsWith("_unknown")));
                if (!ok) add(summary,"first_"+e.failures.get(0),true);
                result.printRecord(e.subject,e.sample,e.event,String.join(";",e.callers),e.passing,
                        e.af,e.ad,e.observedP,display(e.maxP),display(e.z),e.balanced,e.minAlt,
                        e.group==null ? "NA" : e.group.subjects.size(),e.group==null ? "NA" : e.group.median,
                        ok ? "retained" : "excluded",ok ? "NA" : e.failures.get(0),
                        ok ? "NA" : String.join(";",e.failures));
            }
        }
        if (summary.getOrDefault("nonfinite_z",0)>0)
            warnings.add("Check zero or tiny panel SD. As in R, infinite z passes and undefined z fails the z threshold.");
        if (summary.getOrDefault("no_panel_p",0)+summary.getOrDefault("partial_panel_p",0)>0)
            warnings.add("Check incomplete panel P values. All missing fails. Otherwise every observed value must meet both cutoffs.");
        if (summary.getOrDefault("support_unknown",0)>0)
            warnings.add("Missing population support left a recurrence decision undefined. These rows were excluded as by R filter. Restore counts to reassess.");
        if (!entries.isEmpty() && summary.get("after_recurrence")==0)
            warnings.add("No events remained. Review the first-exclusion counts and supplied flags.");
    }


    private static void growth(Path path,Path directory,Map<String,Integer> summary,List<String> warnings) throws IOException {
        var seen=new HashSet<String>();
        try (var table=open(path,"id","preVAF","postVAF","change_in_days");
             var result=output(directory,"growth.tsv","id","preVAF","postVAF","change_in_days",
                     "per_day","sensitivity_per_day","above_0_002_both","status")) {
            for (var row:table) {
                String key=id(row,"id");
                check(seen.add(key),"Duplicate id at row "+row.getRecordNumber());
                double pre=fraction(row,"preVAF"), post=fraction(row,"postVAF");
                double days=number(field(row,"change_in_days"),"change_in_days");
                check(days>0,"Supply a positive interval in days at row "+row.getRecordNumber());
                boolean missing=Double.isNaN(pre) || Double.isNaN(post);
                boolean zero=!missing && (pre==0 || post==0);
                boolean usable=!missing && !zero;
                double growth=usable ? (Math.log(post)-Math.log(pre))/days : Double.NaN;
                check(!usable || Double.isFinite(growth),"Check growth scale at row "+row.getRecordNumber());
                boolean sensitivity=pre>=0.002 && post>=0.002;
                boolean strict=pre>0.002 && post>0.002;
                add(summary,"rows",true);
                add(summary,"missing",missing);
                add(summary,"zero",zero);
                add(summary,"usable",usable);
                add(summary,"sensitivity",sensitivity);
                add(summary,"strictly_above",strict);
                result.printRecord(key,display(pre),display(post),days,display(growth),
                        sensitivity ? growth : "NA",strict,missing ? "missing" : zero ? "zero" : "ok");
            }
        }
        if (summary.getOrDefault("missing",0)+summary.getOrDefault("zero",0)>0)
            warnings.add("A missing or zero VAF has no finite log ratio. Review excluded pairs. No values were imputed.");
        if (!seen.isEmpty() && summary.get("sensitivity")>summary.get("strictly_above"))
            warnings.add("Check boundary pairs at 0.002. Sensitivity follows the published data (>=). Use above_0_002_both for strict >.");
    }

    private static void bins(Path path,Path directory,Map<String,Integer> summary,List<String> warnings) throws IOException {
        String[] labels={"0.2-0.5% VAF","0.5-1% VAF","1-5% VAF",">=5% VAF"};
        var seen=new HashSet<String>();
        var groups=new TreeMap<String,int[]>();
        try (var table=open(path,"id","group_id","stage","average_AF")) {
            for (var row:table) {
                check(seen.add(id(row,"id")),"Duplicate id at row "+row.getRecordNumber());
                String group=field(row,"group_id");
                String stage=id(row,"stage");
                check(stage.equals("pre") || stage.equals("other"),"Use stage pre or other at row "+row.getRecordNumber());
                double af=fraction(row,"average_AF");
                boolean unknown=Double.isNaN(af) || group.equals("NA");
                boolean included=!unknown && stage.equals("pre") && af>=0.002;
                add(summary,"rows",true);
                add(summary,"missing",unknown);
                add(summary,"included",included);
                if (included) {
                    int bin=af<0.005 ? 0 : af<0.01 ? 1 : af<0.05 ? 2 : 3;
                    groups.computeIfAbsent(id(row,"group_id"),k->new int[4])[bin]++;
                }
            }
        }
        summary.put("groups",groups.size());
        try (var result=output(directory,"bins.tsv","group_id","bin","count","total","percentage")) {
            for (var group:groups.entrySet()) {
                int[] counts=group.getValue();
                int total=Arrays.stream(counts).sum();
                for (int i=0;i<counts.length;i++)
                    result.printRecord(group.getKey(),labels[i],counts[i],total,100.0*counts[i]/total);
            }
        }
        if (summary.getOrDefault("missing",0)>0)
            warnings.add("Missing group or VAF excluded from group percentages. Review missingness in summary.tsv.");
        if (groups.isEmpty())
            warnings.add("No observations eligible. Check stage, group and the 0.002 VAF cutoff.");
    }
}
