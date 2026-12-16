/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import org.jlinalg.cli.DavidStatistics.Key;
import org.jlinalg.cli.DavidStatistics.Margins;
import org.jlinalg.cli.DavidStatistics.Row;

final class DavidCli {
    private DavidCli() {}
    private static final String HELP = """
            david chart|cluster --genes IDS.txt --background IDS.txt --annotations MEMBERS.tsv --out NEW
                  [--min-count N] [--max-ease P]
            cluster options: --overlap N --similarity P --kappa-precision exact|two-decimals --initial N --final N --linkage P
            david rescore --input MARGINS.tsv [--mapped-total N] [--complete-family true|false] --out NEW
            Resolved gene IDs: one ID per line. Annotation header: category,term,gene (tab separated).
            Margin header: category,term,count,list_total,pop_hits,pop_total; optional last column cluster.
            chart.tsv reports exact upper-tail Fisher and EASE, log probabilities, point mass and gene coverage.
            read-chart-original and read-clusters-original use upstream readers. Append --help for their options.
            """;
    private static final String MARGIN_HEADER="category\tterm\tcount\tlist_total\tpop_hits\tpop_total";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help") || args[0].equals("-h")) { out.print(HELP);return 0; }
        String op=args[0];
        if (op.equals("read-chart-original") || op.equals("read-clusters-original")) return DavidOriginal.run(args,out,err);
        if (!Set.of("chart","cluster","rescore").contains(op)) {err.println("FAIL2. Unknown DAVID operation. See david --help.");return 2;}
        if (args.length==1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return args.length==1?2:0;
        }
        try {
            Set<String> allowed=new HashSet<>(Set.of("out"));
            if (op.equals("rescore")) allowed.addAll(Set.of("input","mapped-total","complete-family"));
            else allowed.addAll(Set.of("genes","background","annotations","min-count","max-ease"));
            if (op.equals("cluster")) allowed.addAll(Set.of("overlap","similarity","initial","final","linkage","kappa-precision"));
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("DAVID",op,options,out,err,(work,m,warnings)->{
                if (op.equals("rescore")) rescore(options,work,m,warnings);
                else annotate(op,options,work,m,warnings);
            });
        } catch (Exception ex) {err.println("FAIL2. "+ex.getMessage()+". See david "+op+" --help.");return 2;}
    }

    private static Path file(Map<String,String> opts,String key,Map<String,Object> manifest) throws IOException {
        Path f=Path.of(FollowupSupport.required(opts,key));
        manifest.put(key+"_sha256",FollowupSupport.hash(f));
        return f;
    }

    private static Map<String,Integer> ids(Path f) throws IOException {
        var ids=new LinkedHashMap<String,Integer>();
        try (var in=FollowupSupport.textReader(f)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.isEmpty()) continue;
                if (line.isBlank() || line.indexOf('\t')>=0 || !line.equals(line.strip()))
                    throw new IOException("Expected one unpadded canonical gene ID per line in "+f);
                ids.putIfAbsent(line,ids.size());
            }
        }
        if (ids.isEmpty()) throw new IOException("No gene IDs in "+f);
        return ids;
    }

    private static String[] fields(String line,int columns) throws IOException {
        String[] f=line.split("\t",-1);
        if (f.length!=columns || Arrays.stream(f).anyMatch(String::isBlank))
            throw new IOException("Expected "+columns+" populated tab-separated columns");
        return f;
    }

    private static double probability(Map<String,String> opts,String key,double fallback) {
        double p=FollowupSupport.number(opts,key,fallback);
        if (!Double.isFinite(p) || p<0 || p>1) throw new IllegalArgumentException("Expected --"+key+" between 0 and 1");
        return p;
    }

    private record Members(BitSet population,BitSet selected) {
        Members() {this(new BitSet(),new BitSet());}
        void add(int p,Integer q) { population.set(p); if (q!=null) selected.set(q); }
    }

    private static void annotate(String op,Map<String,String> opts,Path work,Map<String,Object> manifest,
                                 List<String> warnings) throws IOException {
        var universe=ids(file(opts,"background",manifest));
        var submitted=ids(file(opts,"genes",manifest));
        var query=new LinkedHashMap<String,Integer>();
        for (String gene:submitted.keySet()) if (universe.containsKey(gene)) query.put(gene,query.size());
        manifest.put("distinct_submitted_genes",submitted.size());
        manifest.put("distinct_background_genes",universe.size());
        manifest.put("mapped_query_genes",query.size());
        if (query.size()<submitted.size()) warnings.add((submitted.size()-query.size())+" submitted genes are absent from the supplied background. Check species, gene ID namespace and mapping release.");
        Map<Key,Members> terms=new TreeMap<>();
        Map<String,Members> totals=new TreeMap<>();
        try (var in=FollowupSupport.textReader(file(opts,"annotations",manifest))) {
            if (!"category\tterm\tgene".equals(in.readLine())) throw new IOException("Expected category, term and gene TSV header");
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] f=fields(line,3);
                Integer p=universe.get(f[2]);
                if (p==null) continue;
                Integer q=query.get(f[2]);
                terms.computeIfAbsent(new Key(f[0],f[1]),k->new Members()).add(p,q);
                totals.computeIfAbsent(f[0],k->new Members()).add(p,q);
            }
        }
        List<Row> rows=new ArrayList<>();
        for (var e:terms.entrySet()) {
            Members m=e.getValue(), t=totals.get(e.getKey().category());
            int hits=m.selected.cardinality();
            if (hits>0) rows.add(new Row(e.getKey(),new Margins(hits,t.selected.cardinality(),
                    m.population.cardinality(),t.population.cardinality()),m.selected));
        }
        Map<String,Integer> correction=DavidStatistics.adjust(rows,true);
        int minCount=FollowupSupport.integer(opts,"min-count",2,1,Integer.MAX_VALUE);
        double maxEase=probability(opts,"max-ease",op.equals("chart")?0.1:1.0);
        double logThreshold=Math.log(maxEase);
        rows.removeIf(r->r.margins.count()<minCount || r.easeLog>logThreshold);
        writeChart(work,rows,query.size(),correction,true,manifest,warnings);
        String[] geneIds=query.keySet().toArray(String[]::new);
        try (var writer=Files.newBufferedWriter(work.resolve("genes.tsv"))) {
            writer.write("category\tterm\tgene\n");
            for (Row r:rows) {
                for (int i=r.queryGenes.nextSetBit(0);i>=0;i=r.queryGenes.nextSetBit(i+1))
                    writer.write(r.key.category()+"\t"+r.key.term()+"\t"+geneIds[i]+"\n");
            }
        }
        if (op.equals("cluster")) {
            String precision=opts.getOrDefault("kappa-precision","exact");
            if (!Set.of("exact","two-decimals").contains(precision))
                throw new IllegalArgumentException("Expected --kappa-precision exact or two-decimals");
            var settings=new DavidClusters.Settings(FollowupSupport.integer(opts,"overlap",3,0,Integer.MAX_VALUE),
                    probability(opts,"similarity",0.5),FollowupSupport.integer(opts,"initial",3,2,Integer.MAX_VALUE),
                    FollowupSupport.integer(opts,"final",3,2,Integer.MAX_VALUE),probability(opts,"linkage",0.5),precision);
            DavidClusters.run(work,rows,query.size(),settings,manifest,warnings);
        }
    }

    private static void rescore(Map<String,String> opts,Path work,Map<String,Object> manifest,List<String>warnings) throws IOException {
        int mapped=FollowupSupport.integer(opts,"mapped-total",0,opts.containsKey("mapped-total")?1:0,Integer.MAX_VALUE);
        String value=opts.getOrDefault("complete-family","false");
        if (!Set.of("true","false").contains(value)) throw new IOException("Expected --complete-family true or false");
        boolean complete=value.equals("true");
        Map<Key,Row> unique=new TreeMap<>();
        Map<String,Set<Key>> groups=new LinkedHashMap<>();
        Map<String,List<Integer>> denominators=new HashMap<>();
        try (var in=FollowupSupport.textReader(file(opts,"input",manifest))) {
            String header=in.readLine();
            boolean grouped=(MARGIN_HEADER+"\tcluster").equals(header);
            if (!grouped && !MARGIN_HEADER.equals(header)) throw new IOException("Unexpected margin columns. See david rescore --help");
            for (String line;(line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] f=fields(line,grouped?7:6);
                Key key=new Key(f[0],f[1]);
                var margins=new Margins(Integer.parseInt(f[2]),Integer.parseInt(f[3]),Integer.parseInt(f[4]),Integer.parseInt(f[5]));
                if (mapped>0 && margins.listTotal()>mapped) throw new IOException("Category list total exceeds --mapped-total: "+key);
                var totals=List.of(margins.listTotal(),margins.popTotal());
                var previous=denominators.putIfAbsent(key.category(),totals);
                if (previous!=null && !previous.equals(totals)) throw new IOException("Different list or population total within category "+key.category()+". Run each gene list separately");
                Row r=unique.get(key);
                if (r==null) unique.put(key,new Row(key,margins,null));
                else if (!grouped || !r.margins.equals(margins)) throw new IOException("Repeated or conflicting term "+key);
                if (grouped && !groups.computeIfAbsent(f[6],g->new LinkedHashSet<>()).add(key))
                    throw new IOException("Repeated term in cluster "+f[6]+": "+key.term());
            }
        }
        var rows=new ArrayList<>(unique.values());
        if (!complete) warnings.add("Adjusted probabilities are NA for partial reports. Supply all positive-hit terms for each category and --complete-family true to calculate corrections.");
        if (mapped==0) warnings.add("Percentage of mapped input genes is NA. Supply --mapped-total to calculate it.");
        writeChart(work,rows,mapped,DavidStatistics.adjust(rows,complete),complete,manifest,warnings);
        if (!groups.isEmpty()) {
            try (var writer=Files.newBufferedWriter(work.resolve("clusters.tsv"))) {
                writer.write("cluster\tenrichment_score\tcategory\tterm\n");
                for (var e:groups.entrySet()) {
                    var members=e.getValue().stream().map(unique::get).toList();
                    double score=DavidStatistics.groupScore(members);
                    for (Row r:members) writer.write(e.getKey()+"\t"+score+"\t"+r.key.category()+"\t"+r.key.term()+"\n");
                }
            }
            manifest.put("supplied_cluster_count",groups.size());
        }
    }

    private static String value(double x) { return Double.isNaN(x)?"NA":Double.toString(x); }

    private static void writeChart(Path work,List<Row> rows,int mapped,Map<String,Integer> families,boolean complete,
                                   Map<String,Object> manifest,List<String> warnings) throws IOException {
        try (var writer=Files.newBufferedWriter(work.resolve("chart.tsv"))) {
            writer.write(MARGIN_HEADER+"\tpercent\tfold_enrichment\tfisher_p\tease_p\tlog10_ease_p\tjackknife_mass_p\tlog10_jackknife_mass_p\tbenjamini\tbonferroni_sidak\n");
            for (Row r:rows) {
                Margins m=r.margins;
                writer.write(String.join("\t",r.key.category(),r.key.term(),Integer.toString(m.count()),
                        Integer.toString(m.listTotal()),Integer.toString(m.popHits()),Integer.toString(m.popTotal()),
                        value(mapped==0?Double.NaN:100.0*m.count()/mapped),value(r.fold),value(Math.exp(r.fisherLog)),
                        value(Math.exp(r.easeLog)),value(r.easeLog/DavidStatistics.LN10),value(Math.exp(r.massLog)),
                        value(r.massLog/DavidStatistics.LN10),value(r.benjamini),value(r.sidak))+"\n");
            }
        }
        try (var writer=Files.newBufferedWriter(work.resolve("families.tsv"))) {
            writer.write("category\tsupplied_positive_hit_terms\tcorrection_family_complete\n");
            for (var f:families.entrySet()) writer.write(f.getKey()+"\t"+f.getValue()+"\t"+complete+"\n");
        }
        manifest.put("output_terms",rows.size());
        manifest.put("complete_test_families",complete);
        manifest.put("mapped_total",mapped==0?"unavailable":mapped);
        if (rows.isEmpty()) warnings.add("No terms met the input and enrichment criteria. Check the identifier namespace, annotation release, background, and thresholds.");
    }
}
