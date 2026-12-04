/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Compares clinically accessible tissues using Aicher et al.'s published event tables. */
final class MajiqCatCli {
    private static final List<String> ORIGINAL_CATS = List.of(
            "Cells - Cultured fibroblasts","Cells - EBV-transformed lymphocytes","Whole Blood");

    private record Event(String gene, String lsv, String junction) {}
    @FunctionalInterface private interface Visitor { void accept(String tissue, Event event) throws IOException; }

    private MajiqCatCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    majiq-cat --consistent TABLE_S4 --inadequate TABLE_S5 --out NEW_DIR
                      Optional --genes GENES.txt --tissues TARGET_TISSUES.txt --cats ACCESSIBLE_TISSUES.txt
                      Lists contain one exact label per line. Tables may be plain TSV or gzip.
                      Defaults to the original three accessible tissues and all other target tissues.
                      Outputs tissue denominators, per-CAT and any/all-CAT counts, and gene-level flags.
                    """);
            return 0;
        }
        try {
            var o = options(args,Set.of("consistent","inadequate","genes","tissues","cats","out"));
            var paths = new TreeMap<String,Path>();
            for (String key : List.of("consistent","inadequate","genes","tissues","cats")) {
                if (o.containsKey(key) || key.equals("consistent") || key.equals("inadequate"))
                    paths.put(key,Path.of(required(o,key)).toRealPath());
            }
            var hashes = new LinkedHashMap<Path,String>();
            for (Path path : paths.values()) hashes.put(path,hash(path));
            externalTransaction(o,"majiq-cat",(dir,manifest) -> {
                var cats = paths.containsKey("cats") ? List.copyOf(labels(paths.get("cats"))) : ORIGINAL_CATS;
                if (cats.size()>62) throw new IOException("At most 62 accessible tissues may be compared in one run.");
                var genes = paths.containsKey("genes") ? labels(paths.get("genes")) : Set.<String>of();
                var selected = paths.containsKey("tissues") ? labels(paths.get("tissues")) : Set.<String>of();
                if (!Collections.disjoint(cats,selected)) throw new IOException("A target tissue also occurs in the accessible tissue list.");
                var catBits = new HashMap<String,Long>();
                for (int i=0;i<cats.size();i++) catBits.put(cats.get(i),1L<<i);
                var inadequate = new HashMap<Event,Long>();
                Set<String> observedCats = scan(paths.get("inadequate"),"psi_max",(t,e) -> {
                    Long bit = catBits.get(t);
                    if (bit!=null && (genes.isEmpty() || genes.contains(e.gene())))
                        inadequate.merge(e,bit,(a,b) -> a|b);
                });
                requireLabels(observedCats,catBits.keySet(),"accessible tissue");
                var byTissue = new TreeMap<String,Map<String,Long>>();
                Set<String> observedTargets = scan(paths.get("consistent"),"psi_min",(t,e) -> {
                    if (catBits.containsKey(t) || (!selected.isEmpty() && !selected.contains(t))) return;
                    Map<String,Long> flags = byTissue.computeIfAbsent(t,k -> new TreeMap<>());
                    if (genes.isEmpty() || genes.contains(e.gene()))
                        flags.merge(e.gene(),inadequate.getOrDefault(e,0L),(a,b) -> a|b);
                });
                requireLabels(observedTargets,selected,"target tissue");
                if (byTissue.isEmpty()) throw new IOException("No eligible target tissue in the consistent-event table.");
                var found = new HashSet<String>();
                byTissue.values().forEach(g -> found.addAll(g.keySet()));
                var missing = new TreeSet<>(genes);
                missing.removeAll(found);
                Files.write(dir.resolve("genes-without-consistent-events.txt"),missing);
                summarize(dir,byTissue,cats);
                var messages = new ArrayList<String>();
                if (!missing.isEmpty()) messages.add(missing.size()+" requested genes lack consistent events in the selected target tissues. See genes-without-consistent-events.txt and check symbol spelling.");
                if (byTissue.values().stream().anyMatch(Map::isEmpty)) messages.add("A target tissue has no qualifying genes. Its percentages are NA. Review panel coverage.");
                if (!messages.isEmpty()) {
                    String notice="WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",messages)+"\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),notice); err.print(notice);
                }
                RegenieRuntime.verify(hashes);
                var inputs = new TreeMap<String,String>();
                paths.forEach((name,p) -> inputs.put(name,hashes.get(p)));
                manifest.put("input_sha256",inputs);
                manifest.put("accessible_tissues",cats);
                manifest.put("target_tissues",byTissue.size());
                manifest.put("requested_genes",genes.size());
                manifest.put("observed_genes",found.size());
                manifest.put("analysis_status",messages.isEmpty() ? "completed" : "completed-with-warnings");
            });
            return 0;
        } catch (Exception e) { err.println("ERROR. "+e.getMessage()); return 2; }
    }

    private static Set<String> labels(Path path) throws IOException {
        var values = new LinkedHashSet<String>();
        try (var in=textReader(path)) {
            for (String line;(line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                if (!line.equals(line.strip()) || line.indexOf('\t')>=0 || !values.add(line))
                    throw new IOException("Require unique unpadded labels, one per line, in "+path);
            }
        }
        if (values.isEmpty()) throw new IOException("Empty label list: "+path);
        return values;
    }

    private static void requireLabels(Set<String> observed, Set<String> requested,String type) throws IOException {
        var absent = new TreeSet<>(requested); absent.removeAll(observed);
        if (!absent.isEmpty()) throw new IOException("Unknown "+type+" in published table: "+String.join(", ",absent));
    }

    private static Set<String> scan(Path path,String statistic,Visitor visitor) throws IOException {
        var tissues=new HashSet<String>();
        try (var in=textReader(path)) {
            String line=in.readLine();
            if (line==null) throw new IOException("Empty event table: "+path);
            List<String> h=Arrays.asList(line.split("\t",-1));
            if (new HashSet<>(h).size()!=h.size() || !h.containsAll(List.of("tissue","gene_name","lsv_id","junction_id",statistic)))
                throw new IOException("Wrong or duplicate event-table columns in "+path+". Expected "+statistic+".");
            int t=h.indexOf("tissue"),g=h.indexOf("gene_name"),l=h.indexOf("lsv_id"),j=h.indexOf("junction_id");
            long n=1;
            while ((line=in.readLine())!=null) {
                n++;
                String[] f=line.split("\t",-1);
                if (f.length!=h.size() || f[t].isBlank() || f[l].isBlank() || f[j].isBlank())
                    throw new IOException("Malformed tissue/event key in "+path+" at line "+n);
                tissues.add(f[t]);
                // A blank gene has no membership in the authors' gene-level aggregation.
                if (!f[g].isBlank()) visitor.accept(f[t],new Event(f[g],f[l],f[j]));
            }
        }
        return tissues;
    }

    private static String percent(int value,int total) { return total==0 ? "NA" : Double.toString(100.0*value/total); }

    private static void summarize(Path out,Map<String,Map<String,Long>> tissues,List<String> cats) throws IOException {
        long allBits=(1L<<cats.size())-1;
        try (var tissue=Files.newBufferedWriter(out.resolve("tissue-summary.tsv"));
             var byCat=Files.newBufferedWriter(out.resolve("tissue-cat.tsv"));
             var detail=Files.newBufferedWriter(out.resolve("gene-tissue.tsv"))) {
            row(tissue,new String[]{"tissue","consistent_genes","inadequate_any","percent_any","inadequate_all","percent_all"});
            row(byCat,new String[]{"tissue","accessible_tissue","consistent_genes","inadequate_genes","percent_inadequate"});
            var header=new ArrayList<>(List.of("tissue","gene_name"));header.addAll(cats);
            row(detail,header.toArray(String[]::new));
            for (var entry:tissues.entrySet()) {
                String name=entry.getKey(); int total=entry.getValue().size(),any=0,all=0;
                int[] count=new int[cats.size()];
                for (var gene:entry.getValue().entrySet()) {
                    long bits=gene.getValue();
                    if (bits!=0) any++;
                    if (bits==allBits) all++;
                    String[] fields=new String[cats.size()+2];fields[0]=name;fields[1]=gene.getKey();
                    for (int i=0;i<cats.size();i++) {
                        boolean missing=(bits & (1L<<i))!=0;
                        if (missing) count[i]++;
                        fields[i+2]=missing ? "1" : "0";
                    }
                    row(detail,fields);
                }
                row(tissue,new String[]{name,""+total,""+any,percent(any,total),""+all,percent(all,total)});
                for (int i=0;i<cats.size();i++)
                    row(byCat,new String[]{name,cats.get(i),""+total,""+count[i],percent(count[i],total)});
            }
        }
    }
}
