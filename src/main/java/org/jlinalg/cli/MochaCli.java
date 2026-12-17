/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import jdistlib.T;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** MoChA SNP-array calling and the serial mCA analyses reported in R019. */
final class MochaCli {
    private MochaCli() {}
    private static final List<String> COHORTS=List.of("Healthy","Carboplatin","PARPi","CarboplatinPARPi");
    private static final List<String> PERIODS=List.of("Both Timepoints","Pre Treatment Only","Post Treatment Only");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    mocha call --bcftools FILE --input PHASED.bcf --genome GRCh37|GRCh38 --out NEW
                      Supply an indexed human array panel with GT, BAF, LRR, ALLELE_A, ALLELE_B and GC.
                      Configure BCFTOOLS_PLUGINS with the trusted 2025-08-19 MoChA plugin.
                      Optional --timeout-seconds 3600. Review calls.tsv, stats.tsv and caller.log.
                    mocha serial --calls EVENTS.csv --timepoints SERIAL.csv --out NEW
                      Use reviewed R019-format tables. No rescue or imputation is performed.
                      Review published and recomputed rates, detection denominators and WARNINGS.md.
                    SKIP3 missing prerequisite. FAIL2 invalid input or analysis error. See docs/literature/mocha.md.""");
            return 0;
        }
        try {
            boolean call=args[0].equals("call");
            if (!call && !args[0].equals("serial")) throw new IOException("Choose call or serial");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),call
                    ? Set.of("bcftools","input","genome","out","timeout-seconds")
                    : Set.of("timepoints","calls","out"));
            return VariantScoreAnalysis.execute("mocha",args[0],opt,out,err,(dir,m,w)->{
                if (call) call(opt,dir,m,w);
                else serial(opt,dir,m,w);
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See mocha --help.");
            return 2;
        }
    }

    private static Path file(Map<String,String> opt,String key) throws IOException {
        var f=Path.of(FollowupSupport.required(opt,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(f) || !Files.isReadable(f))
            throw new VariantScoreAnalysis.Unavailable("Supply a readable --"+key+" file at "+f);
        return f;
    }

    private static void call(Map<String,String> opt, Path dir,Map<String,Object> m,List<String> w) throws Exception {
        Path tool=file(opt,"bcftools"), panel=file(opt,"input");
        if (!Files.isExecutable(tool)) throw new VariantScoreAnalysis.Unavailable("Supply an executable bcftools");
        String genome=FollowupSupport.required(opt,"genome");
        if (!Set.of("GRCh37","GRCh38").contains(genome)) throw new IOException("Select GRCh37 or GRCh38");
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",3600,1,604800);
        if (!Files.isRegularFile(Path.of(panel+".csi")) && !Files.isRegularFile(Path.of(panel+".tbi")))
            throw new VariantScoreAnalysis.Unavailable("Supply the matching CSI or TBI index beside "+panel);
        var log=dir.resolve("external.log");
        try {
            FollowupSupport.process(List.of(tool.toString(),"plugin","-l"),dir,timeout);
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Check bcftools and BCFTOOLS_PLUGINS. "+ex.getMessage());
        }
        if (Files.readAllLines(log).stream().noneMatch(s->s.strip().equals("mocha")))
            throw new VariantScoreAnalysis.Unavailable("Install the matching mocha plugin if permitted and set BCFTOOLS_PLUGINS");
        FollowupSupport.process(List.of(tool.toString(),"view","--no-version","-h",panel.toString()),dir,timeout);
        var header=Files.readAllLines(log);
        for (String tag:List.of("FORMAT=<ID=GT","FORMAT=<ID=LRR","FORMAT=<ID=BAF","INFO=<ID=ALLELE_A",
                "INFO=<ID=ALLELE_B","INFO=<ID=GC")) {
            if (header.stream().noneMatch(s->s.startsWith("##"+tag+",")))
                throw new IOException("Missing array field "+tag+". Supply a prepared phased array panel");
        }
        if (header.stream().anyMatch(s->s.startsWith("##FORMAT=<ID=AD,")))
            throw new IOException("Remove AD from the prepared array input to avoid ambiguous depth mode");
        String[] samples=header.stream().filter(s->s.startsWith("#CHROM\t")).findFirst()
                .orElseThrow(()->new IOException("Missing VCF column names")).split("\t");
        if (samples.length<=9) throw new IOException("Array input has no samples");
        var expected=new HashSet<>(Arrays.asList(samples).subList(9,samples.length));
        if (expected.size()!=samples.length-9) throw new IOException("Duplicate sample names");
        FollowupSupport.process(List.of(tool.toString(),"+mocha","--genome",genome,"--no-version","--calls","calls.tsv",
                "--stats","stats.tsv","--output-type","b","--output","annotated.bcf",panel.toString()),dir,timeout);
        String messages=Files.readString(log);
        Files.move(log,dir.resolve("caller.log"));
        if (!messages.contains("MOCHA 2025-08-19") && !messages.contains("MoChA 2025-08-19"))
            throw new IOException("Expected MoChA 2025-08-19. Check plugin version and BCFTOOLS_PLUGINS");
        for (String line:messages.lines().toList()) if (line.toLowerCase(Locale.ROOT).contains("warning")) w.add(line);
        if (Files.size(dir.resolve("annotated.bcf"))==0) throw new IOException("Empty annotated BCF");
        int n=checkOutputs(dir,genome,expected);
        if (n==0) w.add("No events called. Inspect stats.tsv, phasing and array quality before interpreting an empty result.");
        w.add("Confirm the input was phased and the selected genome matches the panel. The study's reported v10.2.0 has no verified match to this date-versioned release.");
        m.put("plugin","2025-08-19");m.put("genome",genome);m.put("samples",expected.size());m.put("events",n);
    }

    private static int checkOutputs(Path dir,String genome,Set<String> expected) throws IOException {
        Set<String> seen=new HashSet<>();
        try (var stats=AnalysisFileSupport.open(dir.resolve("stats.tsv"),"sample_id","computed_gender","call_rate","n_sites")) {
            for (var row:stats) {
                if (!row.isConsistent() || !seen.add(row.get("sample_id"))) throw new IOException("Invalid sample statistics");
            }
        }
        if (!expected.equals(seen)) throw new IOException("Sample statistics do not match the input");
        int count=0;
        try (var calls=AnalysisFileSupport.open(dir.resolve("calls.tsv"),"sample_id","chrom","beg_"+genome,"end_"+genome,"type","cf")) {
            for (var row:calls) {
                if (!row.isConsistent() || !seen.contains(row.get("sample_id")) || row.get("type").isBlank() ||
                        row.get("chrom").isBlank()) throw new IOException("Invalid MoChA call");
                long start=Long.parseLong(row.get("beg_"+genome)),end=Long.parseLong(row.get("end_"+genome));
                if (start<0 || end<=start) throw new IOException("Invalid event boundaries in calls.tsv");
                count++;
            }
        }
        return count;
    }

    private static CSVParser csv(Path p,String... columns) throws IOException {
        var table=CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true)
                .setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get().parse(Files.newBufferedReader(p));
        for (String col:columns) if (!table.getHeaderMap().containsKey(col)) {
            table.close();
            throw new IOException("Missing column "+col+" in "+p.getFileName());
        }
        return table;
    }

    private record Copy(int chromosome,String type) {}
    private record Group(String cohort,String window) {}

    private static void serial(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        Path events=file(opt,"calls"), times=file(opt,"timepoints");
        int denominator=0;
        var copy=new TreeMap<Copy,Integer>(Comparator.comparingInt(Copy::chromosome).thenComparing(Copy::type));
        try (var tab=csv(events,"chrom","type")) {
            for (var row:tab) {
                if (!row.isConsistent()) throw new IOException("Inconsistent event row "+row.getRecordNumber());
                String type=switch(row.get("type")) {
                    case "CN-LOH" -> "neutral";
                    case "Gain" -> "gain";
                    case "Loss" -> "loss";
                    case "Undetermined" -> "unknown";
                    default -> row.get("type");
                };
                if (Set.of("","Missing","NA").contains(type)) continue;
                String chrom=row.get("chrom").replaceFirst("^chr","");
                denominator++;
                if (chrom.equals("X") || chrom.equals("Y")) continue;
                int c=Integer.parseInt(chrom);
                if (c<1 || c>22) throw new IOException("Expected chromosomes 1–22, X or Y");
                copy.merge(new Copy(c,type),1,Integer::sum);
            }
        }
        if (denominator==0) throw new IOException("No retained copy-change records. Check type values");
        try (var t=output(dir,"copy-change.tsv","chr","COPY_CHANGE","n","prop")) {
            for (var entry:copy.entrySet()) t.printRecord(entry.getKey().chromosome,entry.getKey().type,
                    entry.getValue(),-entry.getValue()/(double)denominator);
        }
        w.add("Figure 4 proportions are negative for the mirrored plot. The denominator includes retained X and Y records before autosomal display filtering.");
        Map<Group,Set<String>> patients=new HashMap<>();
        Map<String,List<Double>> rates=new LinkedHashMap<>();
        int eligible=0,missing=0,differ=0,included=0;
        try (var tab=csv(times,"PatientID","Cohort","event","mCA_Detected","cf_pre","cf_post","change_in_days","growth_rate");
             var t=output(dir,"growth.tsv","record","Cohort","mCA_Detected","reported","calculated","difference")) {
            for (var row:tab) {
                if (!row.isConsistent()) throw new IOException("Inconsistent timepoint row "+row.getRecordNumber());
                String period=row.get("mCA_Detected"), cohort=row.get("Cohort"),id=row.get("PatientID");
                if (!row.get("event").equals("mCA") || period.equals("Pre-Pre Treatment Only") ||
                        period.equals("Post-Post Treatment Only")) continue;
                if (!PERIODS.contains(period) || !COHORTS.contains(cohort) || id.isBlank() || id.equals("NA"))
                    throw new IOException("Check detection, cohort and PatientID on timepoint row "+row.getRecordNumber());
                patients.computeIfAbsent(new Group(cohort,period),k->new HashSet<>()).add(id);
                eligible++;
                String value=row.get("growth_rate");
                if (Set.of("","NA","NaN","Inf","-Inf","Infinity","-Infinity").contains(value)) { missing++; continue; }
                double rate=Double.parseDouble(value);
                if (!Double.isFinite(rate)) throw new IOException("Nonfinite growth at row "+row.getRecordNumber());
                double before=positive(row,"cf_pre"), after=positive(row,"cf_post"), days=positive(row,"change_in_days");
                if (before>1 || after>1) throw new IOException("Use fractions in (0,1] on row "+row.getRecordNumber());
                double calculated=(Math.log(after)-Math.log(before))/days;
                if (!Double.isFinite(calculated)) throw new IOException("Invalid growth calculation on row "+row.getRecordNumber());
                if (Math.abs(calculated-rate)>1e-9) differ++;
                rates.computeIfAbsent(cohort,k->new ArrayList<>()).add(rate);
                included++;
                t.printRecord(row.getRecordNumber(),cohort,period,rate,calculated,rate-calculated);
            }
        }
        if (eligible==0) throw new IOException("No eligible autosomal mCA timepoints");
        if (missing>0) w.add(missing+" missing or nonfinite growth values omitted from the model. Detection counts use all eligible events.");
        if (differ>0) w.add(differ+" rates differ by over 1e-9 per day. Inspect dates and reviewed cell fractions. Models use reported rates.");
        try (var t=output(dir,"detection.tsv","Cohort","mCA_Detected","total_patients","total_samples","proportion")) {
            for (String cohort:COHORTS) {
                Set<String> people=new HashSet<>();
                int total=0;
                for (String period:PERIODS) {
                    var ids=patients.getOrDefault(new Group(cohort,period),Set.of());
                    people.addAll(ids);total+=ids.size();
                }
                if (total>people.size()) w.add(cohort+" has "+people.size()+" distinct patients across "+total+
                        " patient-category pairs. Figure 5B divides by the sum of category counts.");
                for (String period:PERIODS) {
                    int n=patients.getOrDefault(new Group(cohort,period),Set.of()).size();
                    if (n>0) t.printRecord(cohort,period,n,total,n/(double)total);
                }
            }
        }
        try (var t=output(dir,"contrasts.tsv","baseline","comparison","n_baseline","n_comparison","df","estimate","std_error","p")) {
            fits(rates,COHORTS,t,w);
            fits(rates,List.of("Carboplatin","PARPi"),t,w);
        }
        w.add("This study analysis uses reviewed cell fractions and event-level Gaussian models. It does not infer visually rescued events or adjust for repeated individuals.");
        m.put("copy_denominator",denominator);m.put("detection_events",eligible);m.put("growth_events",included);
        m.put("rate_discrepancies",differ);
    }

    private static double positive(CSVRecord row,String field) throws IOException {
        double d=Double.parseDouble(row.get(field));
        if (!(d>0 && Double.isFinite(d))) throw new IOException("Expected positive "+field+" on row "+row.getRecordNumber());
        return d;
    }

    // A one-factor Gaussian identity-link fit has one mean per observed level and pooled residual variance.
    private static void fits(Map<String,List<Double>> values,List<String> levels,VariantScoreAnalysis.TableWriter t,
            List<String> w) throws IOException {
        Map<String,Double> means=new LinkedHashMap<>();
        double sse=0;
        int df=0;
        for (String label:levels) {
            List<Double> v=values.get(label);
            if (v==null) continue;
            double mean=v.stream().mapToDouble(Double::doubleValue).average().orElseThrow();
            means.put(label,mean);
            df+=v.size()-1;
            for (double d:v) sse+=(d-mean)*(d-mean);
        }
        String base=levels.get(0);
        if (!means.containsKey(base) || means.size()<2 || df<=0 || sse<=0 || !Double.isFinite(sse)) {
            w.add("No usable "+base+" model. Check group coverage, residual degrees of freedom and variance.");
            return;
        }
        int n0=values.get(base).size();
        for (String label:means.keySet()) if (!label.equals(base)) {
            int n1=values.get(label).size();
            double beta=means.get(label)-means.get(base);
            double se=Math.sqrt((sse/df)*(1.0/n0+1.0/n1));
            double p=2*T.cumulative(Math.abs(beta/se),df,false,false);
            t.printRecord(base,label,n0,n1,df,beta,se,p);
        }
    }
}
