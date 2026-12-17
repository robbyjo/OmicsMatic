/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Statistical analysis of prepared, single-sample human tumor data. */
final class SigProfilerCli {
    private SigProfilerCli() {}
    private record Key(String sample, String group) {}
    private static final class Span {
        final String chrom;
        int start, end;
        Span(String c, int p) { chrom=c; start=end=p; }
        void include(String c, int p) throws IOException {
            if (!chrom.equals(c)) throw new IOException("An event crosses chromosomes. Check sample and group identifiers");
            start=Math.min(start,p);
            end=Math.max(end,p);
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    sigprofiler simulate --burden SBS6144.tsv --assembly GRCh37 --python EXE --out NEW
                    sigprofiler clusters --observed SNVS.tsv --null NULL.tsv --assembly GRCh37 --python EXE --out NEW
                    sigprofiler overlap --calls CALLS.tsv --amplicons TABLE.tsv --out NEW
                    Simulate and clusters take one human tumor, GRCh37 or GRCh38, optional --seed 407 and --timeout 3600.
                    Use Python 3.9 with the pinned release environment and preinstalled reference. Runs 100 replicates.
                    Overlap counts distinct class 2 groups across the intervals of each amplicon.
                    SKIP3 missing runtime or data. FAIL2 invalid input or calculation. Inspect WARNINGS.md.
                    See docs/literature/sigprofiler.md for exact inputs and validation limits.""");
            return 0;
        }
        try {
            var keys = switch (args[0]) {
                case "simulate" -> Set.of("burden","assembly","python","seed","timeout","out");
                case "clusters" -> Set.of("observed","null","assembly","python","seed","timeout","out");
                case "overlap" -> Set.of("calls","amplicons","out");
                default -> throw new IllegalArgumentException("Select simulate, clusters or overlap");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("sigprofiler",args[0],opts,out,err,(dir,m,w) -> {
                if (args[0].equals("overlap")) overlap(opts,dir,m,w);
                else execute(args[0],opts,dir,m,w);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sigprofiler --help.");
            return 2;
        }
    }

    private static void execute(String op, Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        String assembly=FollowupSupport.required(opts,"assembly");
        if (!Set.of("GRCh37","GRCh38").contains(assembly)) throw new IOException("Select GRCh37 or GRCh38");
        int timeout=positive(opts.getOrDefault("timeout","3600"),"timeout");
        int seed=positive(opts.getOrDefault("seed","407"),"seed");
        if (!opts.containsKey("python")) throw new VariantScoreAnalysis.Unavailable("Supply --python from the documented Python 3.9 environment");
        Path python=Path.of(opts.get("python")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(python)) throw new VariantScoreAnalysis.Unavailable("Restore the specified Python 3.9 environment");
        boolean sim=op.equals("simulate");
        Path stage=Files.createDirectory(dir.resolve("input"));
        for (String field : sim ? List.of("burden") : List.of("observed","null")) {
            Pin pin=input(opts,field);
            Path copy=Files.copy(pin.path(),stage.resolve(field+".tsv"));
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(copy))) throw new IOException("Input changed during copy");
            m.put(field+"_sha256",pin.sha256());
        }
        m.put("assembly",assembly);
        m.put("replicates",100);
        m.put("seed",seed);
        m.put("release",sim ? "SigProfilerSimulator 1.1.4" : "SigProfilerClusters 1.0.11");
        Path script=Files.writeString(stage.resolve("run.py"),SigProfilerRuntime.SCRIPT);
        Path log=dir.resolve("runtime.log");
        m.put("adapter_sha256",FollowupSupport.hash(script));
        int rc=process(List.of(python.toString(),"-I","-B",script.toString(),op,assembly,Integer.toString(seed)),log,stage,timeout);
        if (rc==3) throw new VariantScoreAnalysis.Unavailable("Check the pinned Python 3.9 dependencies and human reference. "+diagnostic(log));
        if (rc!=0) throw new IOException("SigProfiler exited "+rc+". Check inputs and release versions. "+diagnostic(log));
        for (String product : sim ? List.of("null.tsv","references.tsv") : List.of("calls.tsv","cutoffs.tsv")) {
            Path src=stage.resolve(product);
            if (!Files.isRegularFile(src) || Files.size(src)==0) throw new IOException("Incomplete output "+product);
            Files.move(src,dir.resolve(product));
        }
        if (sim) {
            try (var r=open(dir.resolve("null.tsv"),"simulation","chrom","pos","ref","alt")) {
                var n=new int[100];
                for (var row:r) {
                    int i=positive(field(row,"simulation"),"simulation");
                    if (i>100) throw new IOException("Invalid replicate number");
                    n[i-1]++;
                }
                if (n[0]==0 || Arrays.stream(n).distinct().count()!=1) throw new IOException("Unequal replicate burdens");
                m.put("replicate_size",n[0]);
            }
        } else {
            int absent=0, total=0, kataegis=0;
            try (var r=open(dir.resolve("calls.tsv"),"sample","chrom","pos","class","group")) {
                for (var row:r) {
                    total++;
                    String c=field(row,"class");
                    if (c.equals("unclassified")) absent++;
                    if (c.equals("2")) kataegis++;
                }
            }
            if (total==0) throw new IOException("No mutation statuses");
            if (absent>0) warnings.add("The original classifier left "+absent+" clustered calls without a subclass. "
                    +"This can affect the final group. Review unclassified rows before counting events.");
            if (kataegis==0) warnings.add("No reported class 2 calls. Check the unclassified count before interpreting this result.");
            warnings.add("In SigProfilerClusters 1.0.11 the density peak calculation reuses a simulated sample. "
                    +"Review regional cutoffs and keep the original version and seed with results.");
            m.put("observed",total);
            m.put("class2_calls",kataegis);
            m.put("unclassified",absent);
        }
        FollowupSupport.removeTree(stage);
    }

    private static void overlap(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w) throws IOException {
        Pin calls=input(opts,"calls"), amps=input(opts,"amplicons");
        var spans=new LinkedHashMap<Key,Span>();
        var samples=new HashSet<String>();
        int unresolved=0;
        try (var r=open(calls.path(),"sample","chrom","pos","class","group")) {
            for (var row:r) {
                String sample=field(row,"sample"), chrom=field(row,"chrom"), type=field(row,"class");
                samples.add(sample);
                int pos=positive(field(row,"pos"),"position");
                if (!Set.of("1a","1b","1c","2","3","unclassified","outside").contains(type))
                    throw new IOException("Unknown subclass at row "+row.getRecordNumber());
                if (type.equals("unclassified")) unresolved++;
                if (!type.equals("2")) continue;
                String group=field(row,"group");
                if (group.equals(".") || group.equals("NA")) throw new IOException("Supply a group for each class 2 call");
                spans.computeIfAbsent(new Key(sample,group),k -> new Span(chrom,pos)).include(chrom,pos);
            }
        }
        if (samples.isEmpty()) throw new IOException("No sample statuses in calls");
        if (unresolved>0) w.add("Excluded "+unresolved+" calls with no subclass. Inspect the source before comparing rates.");
        var bySample=new HashMap<String,List<Key>>();
        try (var events=output(dir,"events.tsv","sample","group","chrom","start","end")) {
            for (var e:spans.entrySet()) {
                var k=e.getKey();
                var v=e.getValue();
                events.printRecord(k.sample,k.group,v.chrom,v.start,v.end);
                bySample.computeIfAbsent(k.sample,id -> new ArrayList<>()).add(k);
            }
        }
        var pattern=java.util.regex.Pattern.compile("([^:,\\s]+):([0-9]+)-([0-9]+)");
        var seen=new HashSet<Key>();
        int unmatched=0;
        long intervalCount=0;
        try (var r=open(amps.path(),"sample","amplicon","intervals","category");
             var rates=output(dir,"rates.tsv","sample","amplicon","category","intervals","events","per_interval","log10_one_plus_rate");
             var links=output(dir,"overlaps.tsv","sample","amplicon","group")) {
            for (var row:r) {
                String sample=field(row,"sample"), id=field(row,"amplicon"), cat=field(row,"category");
                if (!seen.add(new Key(sample,id))) throw new IOException("Duplicate amplicon "+sample+" "+id);
                if (!cat.equals("ecDNA") && !cat.equals("ChrAmp")) throw new IOException("Use ecDNA or ChrAmp");
                String[] ranges=field(row,"intervals").split(",",-1);
                intervalCount+=ranges.length;
                var hits=new LinkedHashSet<String>();
                for (String interval:ranges) {
                    var match=pattern.matcher(interval);
                    if (!match.matches()) throw new IOException("Use chrom:start-end for "+id);
                    int start=positive(match.group(2),"interval start"), end=positive(match.group(3),"interval end");
                    if (end<start) throw new IOException("Reversed interval for "+id);
                    for (Key event:bySample.getOrDefault(sample,List.of())) {
                        var span=spans.get(event);
                        if (match.group(1).equals(span.chrom) && start<=span.end && end>=span.start) hits.add(event.group);
                    }
                }
                if (!samples.contains(sample)) {
                    unmatched++;
                    rates.printRecord(sample,id,cat,ranges.length,"NA","NA","NA");
                    continue;
                }
                for (String event:hits) links.printRecord(sample,id,event);
                double rate=(double)hits.size()/ranges.length;
                rates.printRecord(sample,id,cat,ranges.length,hits.size(),rate,Math.log10(1+rate));
            }
        }
        if (seen.isEmpty()) throw new IOException("No amplicons to compare");
        if (unmatched>0) w.add("No matching call table for "+unmatched+" amplicons. Rates are NA. Check sample IDs.");
        if (spans.isEmpty()) w.add("No class 2 groups were supplied. Confirm classification succeeded.");
        m.put("amplicons",seen.size());
        m.put("intervals",intervalCount);
        m.put("class2_events",spans.size());
        m.put("missing_amplicons",unmatched);
        m.put("calls_sha256",calls.sha256());
        m.put("amplicons_sha256",amps.sha256());
        calls.check();
        amps.check();
    }
}
