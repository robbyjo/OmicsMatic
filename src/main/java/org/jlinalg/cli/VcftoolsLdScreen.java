/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.DiploidPairLd;
import org.jlinalg.genetics.DiploidPairLd.Test;
import static org.jlinalg.genetics.DiploidPairLd.Estimator.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.LdScreenPanel.Site;

/** Many-to-many association screening with marker resolution and a separate reported-pair audit. */
final class VcftoolsLdScreen {
    static final String HELP = """
            vcftools ld-screen --input PANEL.vcf[.gz] --queries EVENTS.tsv --targets TRAITS.tsv
                  --mode genotype|haplotype|both --window-bp INTEGER|all --out NEW_DIRECTORY
                  [--min-r2 0.8] [--keep IDS.txt] [--reported PAIRS.tsv] [--write-all true|false]
            Supply ID and EVENT, ID and TRAIT, and optionally ID1, ID2 and ROW as tab-separated
            headers. Use the same assembly. Tests within chromosomes use strict R² > cutoff.
            Same-record overlaps are separate from LD. See docs/literature/ld-screen.md.
            """;
    private static final String FIELDS="ID1\tID2\tRELATION\tN_INDV\tGENO_R2\tHAP_R2\tGENO_PASS\tHAP_PASS\tPHASE_CONFLICT";
    private static final String NA="NA";
    private final Map<String,Set<String>> queries,targets;
    private final LdScreenPanel panel;
    private final boolean dosage,phased,writeAll;
    private final int window;
    private final BigDecimal threshold;
    private long evaluated,hits,direct,conflicts,undefined,discordant,joined;
    private int unavailable;
    private record Target(String id,Site site) {}
    private record Comparison(String relation,Test geno,Test hap,boolean phaseConflict) {
        private static boolean pass(Test t) {return t!=null && t.passes();}
        private static boolean defined(Test t) {return t!=null && Double.isFinite(t.estimate().rSquared());}
        boolean identity() {return relation.equals("same_id") || relation.equals("alias");}
        boolean linked() {return pass(geno) || pass(hap);}
        String status() {
            if (!relation.equals("ld")) return relation;
            if (linked()) return "linked";
            if (phaseConflict) return "phase_conflict";
            return defined(geno) || defined(hap)?"below":"undefined";
        }
        private static String r2(Test t) {return t==null?NA:Double.toString(t.estimate().rSquared());}
        private static String flag(Test t) {return defined(t)?Boolean.toString(t.passes()):NA;}
        String row(String a,String b) {
            Test t=geno==null?hap:geno;
            return String.join("\t",a,b,relation,t==null?NA:Integer.toString(t.estimate().individuals()),
                    r2(geno),r2(hap),flag(geno),flag(hap),Boolean.toString(phaseConflict));
        }
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP);return 0; }
        try {
            var o=options(args,Set.of("input","out","queries","targets","keep","mode","window-bp",
                    "min-r2","reported","write-all"));
            for (String key:List.of("input","queries","targets","mode","window-bp","out")) required(o,key);
            transaction(o,"vcftools-ld-screen",(dir,log)->{
                Map<String,String> hashes=new LinkedHashMap<>();
                for (String key:List.of("queries","targets","keep","reported"))
                    if (o.containsKey(key)) hashes.put(key,hash(Path.of(required(o,key))));
                var screen=new VcftoolsLdScreen(o);
                screen.write(dir,o,log,err);
                for (var entry:hashes.entrySet())
                    if (!entry.getValue().equals(hash(Path.of(o.get(entry.getKey())))))
                        throw new IOException("Input changed during analysis: "+entry.getKey());
                if (!(log.get("input_sha256") instanceof Map<?,?> inputs)
                        || !hash(Path.of(o.get("input"))).equals(inputs.get("input")))
                    throw new IOException("Panel changed during analysis");
                log.put("screen_input_sha256",hashes);
            });
            out.println("LD screen written to "+o.get("out"));
            return 0;
        } catch (NoSuchFileException e) {
            err.println("SKIP3. Restore the missing file "+e.getFile()+" and retry.");return 3;
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check IDs, phase, GT and options, then use a fresh output directory.");return 2;
        }
    }

    private VcftoolsLdScreen(Map<String,String> o) throws IOException {
        String mode=o.get("mode");
        if (!Set.of("genotype","haplotype","both").contains(mode)) throw new IOException("Invalid --mode");
        dosage=!mode.equals("haplotype");
        phased=!mode.equals("genotype");
        writeAll=bool(o,"write-all",false);
        String cutoff=o.getOrDefault("min-r2","0.8");
        if (!cutoff.matches("(?:0|1|0?\\.[0-9]{1,32}|1\\.0{1,32})")) throw new IOException("Use a decimal --min-r2 between 0 and 1");
        threshold=new BigDecimal(cutoff);
        window=o.get("window-bp").equals("all")?Integer.MAX_VALUE:integer(o,"window-bp",0,0,Integer.MAX_VALUE);
        queries=labels(Path.of(o.get("queries")),"EVENT");
        targets=labels(Path.of(o.get("targets")),"TRAIT");
        Set<String> wanted=new LinkedHashSet<>(queries.keySet());
        wanted.addAll(targets.keySet());
        var keep=o.containsKey("keep")?VcftoolsCli.readKeep(Path.of(o.get("keep"))):null;
        panel=new LdScreenPanel(Path.of(o.get("input")),wanted,keep,phased);
    }

    private static Map<String,Set<String>> labels(Path file,String name) throws IOException {
        Map<String,Set<String>> result=new LinkedHashMap<>();
        try (var in=textReader(file)) {
            String header="ID\t"+name;
            if (!header.equals(in.readLine())) throw new IOException("Expected "+header+" header");
            for (String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=2 || line.equals(header) || f[0].equals(".") || f[0].isBlank()
                        || f[0].matches(".*[;\\s].*") || f[1].isBlank())
                    throw new IOException("Invalid "+name+" record in "+file);
                result.computeIfAbsent(f[0],k->new LinkedHashSet<>()).add(f[1]);
            }
        }
        if (result.isEmpty()) throw new IOException("Empty "+name+" list");
        return result;
    }

    private Comparison compare(String a,String b,Site x,Site y) {
        if (x==null || y==null) return new Comparison("unavailable",null,null,false);
        if (!x.locus().chrom().equals(y.locus().chrom())) return new Comparison("different_chromosome",null,null,false);
        if (Math.abs(x.locus().pos()-y.locus().pos())>window) return new Comparison("outside_window",null,null,false);
        if (x==y) return new Comparison(a.equals(b)?"same_id":"alias",null,null,false);
        boolean conflict=phased && !x.samePhase(y);
        return new Comparison("ld",
                dosage?DiploidPairLd.above(x.calls(),y.calls(),GENOTYPE,threshold):null,
                phased && !conflict?DiploidPairLd.above(x.calls(),y.calls(),HAPLOTYPE,threshold):null,conflict);
    }

    private static int lowerBound(List<Target> entries,long start) {
        int lo=0,hi=entries.size();
        while (lo<hi) {
            int mid=(lo+hi)>>>1;
            if (entries.get(mid).site.locus().pos()<start) lo=mid+1;
            else hi=mid;
        }
        return lo;
    }

    private void screen(Path dir) throws IOException {
        Map<String,List<Target>> byChrom=new HashMap<>();
        for (String id:targets.keySet()) {
            var site=panel.site(id);
            if (site!=null) byChrom.computeIfAbsent(site.locus().chrom(),k->new ArrayList<>()).add(new Target(id,site));
        }
        for (var group:byChrom.values()) group.sort(Comparator.comparingInt(t->t.site.locus().pos()));
        try (var links=Files.newBufferedWriter(dir.resolve("links.tsv"));
             var table=Files.newBufferedWriter(dir.resolve("event-traits.tsv"));
             var summary=Files.newBufferedWriter(dir.resolve("queries.tsv"));
             var all=writeAll?Files.newBufferedWriter(dir.resolve("pairs.tsv")):null) {
            links.write(FIELDS+"\n");
            table.write("ID1\tID2\tEVENT\tTRAIT\tRELATION\tGENO_PASS\tHAP_PASS\n");
            summary.write("ID\tSTATUS\tTESTED\tLINKED\tDIRECT\tOUTSIDE_WINDOW\tOTHER_CHROM\tUNAVAILABLE\tPHASE_SKIPPED\n");
            if (all!=null) all.write(FIELDS+"\tSTATUS\n");
            int resolved=byChrom.values().stream().mapToInt(List::size).sum();
            for (String a:queries.keySet()) {
                Site x=panel.site(a);
                if (x==null) {
                    summary.write(a+"\t"+panel.marker(a).status()+"\t0\t0\t0\t0\t0\t"+targets.size()+"\t0\n");
                    continue;
                }
                List<Target> group=byChrom.getOrDefault(x.locus().chrom(),List.of());
                long pos=x.locus().pos(),n=0,d=0,h=0,skipped=0;
                for (int j=lowerBound(group,pos-window);j<group.size();j++) {
                    Target t=group.get(j);
                    if (t.site.locus().pos()>pos+window) break;
                    String b=t.id;
                    var c=compare(a,b,x,t.site);
                    if (all!=null) all.write(c.row(a,b)+"\t"+c.status()+"\n");
                    if (c.identity()) {d++;direct++;}
                    else {
                        if (c.phaseConflict) conflicts++;
                        if (c.geno==null && c.hap==null) {skipped++;continue;}
                        n++;evaluated++;
                        if ((c.geno!=null && !Comparison.defined(c.geno)) || (c.hap!=null && !Comparison.defined(c.hap)))
                            undefined++;
                        if (Comparison.defined(c.geno) && Comparison.defined(c.hap) && c.geno.passes()!=c.hap.passes()) discordant++;
                        if (!c.linked()) continue;
                        h++;hits++;
                    }
                    links.write(c.row(a,b)+"\n");
                    for (String event:queries.get(a)) for (String trait:targets.get(b)) {
                        table.write(String.join("\t",a,b,event,trait,c.relation,Comparison.flag(c.geno),Comparison.flag(c.hap))+"\n");
                        joined++;
                    }
                }
                summary.write(a+"\tok\t"+n+"\t"+h+"\t"+d+"\t"+(group.size()-n-d-skipped)+"\t"+
                        (resolved-group.size())+"\t"+(targets.size()-resolved)+"\t"+skipped+"\n");
            }
        }
    }

    private void audit(Path source,Path dir,Map<String,Object> log) throws IOException {
        var counts=new TreeMap<String,Long>();
        try (var in=textReader(source);var w=Files.newBufferedWriter(dir.resolve("reported.tsv"))) {
            String header="ID1\tID2\tROW";
            if (!header.equals(in.readLine())) throw new IOException("Expected "+header+" header");
            w.write("ROW\tSTATUS\t"+FIELDS+"\n");
            for (String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=3 || f[2].isBlank() || line.equals(header)
                        || !queries.containsKey(f[0]) || !targets.containsKey(f[1]))
                    throw new IOException("Every reported pair must name a supplied query, target and source row");
                var c=compare(f[0],f[1],panel.site(f[0]),panel.site(f[1]));
                w.write(f[2]+"\t"+c.status()+"\t"+c.row(f[0],f[1])+"\n");
                counts.merge(c.status(),1L,Long::sum);
            }
        }
        if (counts.isEmpty()) throw new IOException("Empty --reported table");
        log.put("reported_status_counts",counts);
    }

    private void write(Path dir,Map<String,String> o,Map<String,Object> log,PrintStream err) throws IOException {
        var ids=new LinkedHashSet<>(queries.keySet());
        ids.addAll(targets.keySet());
        try (var markers=Files.newBufferedWriter(dir.resolve("markers.tsv"))) {
            markers.write("ID\tSTATUS\tCHROM\tPOS\tREF\tALT\tEVENTS\tTRAITS\n");
            for (String id:ids) {
                var m=panel.marker(id);
                String loc="NA\tNA\tNA\tNA";
                if (m.site()==null) unavailable++;
                else {
                    var l=m.site().locus();
                    loc=l.chrom()+"\t"+l.pos()+"\t"+l.ref()+"\t"+l.alt();
                }
                markers.write(String.join("\t",id,m.status(),loc,Integer.toString(queries.getOrDefault(id,Set.of()).size()),
                        Integer.toString(targets.getOrDefault(id,Set.of()).size()))+"\n");
            }
        }
        screen(dir);
        if (o.containsKey("reported")) audit(Path.of(o.get("reported")),dir,log);
        log.put("samples",panel.individuals);log.put("cutoff_exclusive",threshold.toPlainString());
        log.put("query_ids",queries.size());log.put("target_ids",targets.size());log.put("unavailable_ids",unavailable);
        log.put("evaluated_distinct_records",evaluated);log.put("above_cutoff_pairs",hits);
        log.put("direct_overlaps",direct);log.put("phase_conflicts",conflicts);
        log.put("phase_skipped_pairs",dosage?0L:conflicts);
        log.put("undefined_pairs",undefined);log.put("estimator_disagreements",discordant);log.put("event_trait_rows",joined);
        var warnings=new ArrayList<String>();
        if (unavailable>0) warnings.add(unavailable+" unresolved markers. Check markers.tsv for missing, ambiguous or unsupported sites. Supply a matched, normalized panel.");
        if (evaluated==0) warnings.add("No distinct-record LD comparisons. Check marker availability, phase sets, chromosomes and window.");
        if (direct>0) warnings.add(direct+" direct overlaps. Do not count identities or aliases as measured LD.");
        if (undefined>0) warnings.add(undefined+" pairs have undefined correlations. Review sample overlap and polymorphism.");
        if (phased) warnings.add("Verify common phase for phased GT calls without explicit phase sets.");
        if (conflicts>0) warnings.add(conflicts+" phase-set conflicts. Haplotype LD is unavailable for those pairs.");
        if (discordant>0) warnings.add(discordant+" pairs pass only one estimator. Check the mode-specific flags.");
        warnings.add("Event and trait labels are candidate joins. For published pairs use reported.tsv with the original row numbers. Verify build, panel ancestry and sample selection.");
        Files.writeString(dir.resolve("WARNINGS.md"),"# LD screen review\n\n"+String.join("\n\n",warnings)+"\n");
        for (String warning:warnings) err.println("WARNING. "+warning);
    }
}
