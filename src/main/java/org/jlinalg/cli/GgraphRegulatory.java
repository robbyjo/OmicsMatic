/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Source-table and vertex aesthetic preparation of P100's ggraph Fig 4d notebook. */
final class GgraphRegulatory {
    private GgraphRegulatory() {}
    static final String HELP = """
        ggraph style-regulatory --interactions TSV --differential TSV [--regulators TSV] [--top 50|all]
            [--from-column TF] [--to-column target] [--importance-column importance] [--gene-column names]
            [--fold-column logfoldchanges] [--p-column pvals_adj] --out NEW
        """;
    static final Set<String> OPTIONS=Set.of("interactions","differential","regulators","top","from-column",
        "to-column","importance-column","gene-column","fold-column","p-column");

    private record Expression(double fold,double p) {
        boolean significant() { return p<=.01; }
        boolean colored() { return significant() && (fold>.1 || fold<.1); }
    }
    private static String id(String value, long line) throws IOException {
        if (value.isBlank() || value.equals("\\N")) throw new IOException("Missing node identifier at line "+line);
        return value;
    }
    private static Map<String,Expression> expression(Path file,String name,String fold,String p) throws IOException {
        var result=new HashMap<String,Expression>();
        try (var table=new GwasE2gTsv(file,name,fold,p)) {
            while (table.next()) {
                String gene=id(table.get(name),table.line());
                double fc=GgraphGradient.value(table.get(fold)), q=GgraphGradient.value(table.get(p));
                if (Double.isInfinite(fc) || Double.isInfinite(q) || q<0 || q>1)
                    throw new IOException("Expected a finite fold change and adjusted P in [0,1], or missing data, for "+gene);
                Expression row=new Expression(fc,q);
                Expression previous=result.putIfAbsent(gene,row);
                if (previous!=null && !previous.equals(row))
                    throw new IOException("Conflicting differential-expression rows for "+gene);
            }
        }
        return result;
    }
    private static Set<String> regulators(Path file) throws IOException {
        var selected=new HashSet<String>();
        try (var table=new GwasE2gTsv(file,"name")) {
            while (table.next()) selected.add(id(table.get("name"),table.line()));
        }
        return selected;
    }
    private static Map<String,PriorityQueue<Double>> cutoffs(Path edges,String from,String score,Set<String> wanted,int n) throws IOException {
        var group=new HashMap<String,PriorityQueue<Double>>();
        if (n==0) return group;
        try (var table=new GwasE2gTsv(edges,from,score)) {
            while (table.next()) {
                String tf=id(table.get(from),table.line());
                if (wanted!=null && !wanted.contains(tf)) continue;
                double value=GgraphGradient.value(table.get(score));
                if (Double.isNaN(value)) continue;
                if (!Double.isFinite(value)) throw new IOException("Nonfinite importance for "+tf);
                var heap=group.computeIfAbsent(tf,k->new PriorityQueue<>());
                if (heap.size()<n) heap.add(value);
                else if (value>heap.element()) {heap.remove();heap.add(value);}
            }
        }
        return group;
    }

    static Map<String,Object> run(Map<String,String> opts,Path products) throws IOException {
        Path interactions=GgraphCli.file(opts,"interactions");
        String from=opts.getOrDefault("from-column","TF"), to=opts.getOrDefault("to-column","target");
        String importance=opts.getOrDefault("importance-column","importance");
        var diff=expression(GgraphCli.file(opts,"differential"),opts.getOrDefault("gene-column","names"),
            opts.getOrDefault("fold-column","logfoldchanges"),opts.getOrDefault("p-column","pvals_adj"));
        var wanted=opts.containsKey("regulators")?regulators(GgraphCli.file(opts,"regulators")):null;
        int n="all".equals(opts.get("top"))?0:FollowupSupport.integer(opts,"top",50,1,Integer.MAX_VALUE);
        var ranked=cutoffs(interactions,from,importance,wanted,n);
        var sources=new LinkedHashSet<String>();
        var targets=new LinkedHashSet<String>();
        long input=0, emitted=0, missing=0;
        try (var table=new GwasE2gTsv(interactions,from,to,importance);
             var out=Files.newBufferedWriter(products.resolve("edges.tsv"))) {
            out.write("from\tto\tweight\n");
            while (table.next()) {
                input++;
                String a=id(table.get(from),table.line()), b=id(table.get(to),table.line());
                if (wanted!=null && !wanted.contains(a)) continue;
                String raw=table.get(importance);
                double score=GgraphGradient.value(raw);
                if (Double.isInfinite(score)) throw new IOException("Nonfinite importance for "+a);
                if (Double.isNaN(score)) { missing++; if (n!=0) continue; }
                if (n!=0 && score<ranked.get(a).element()) continue;
                sources.add(a);targets.add(b);
                out.write(a+"\t"+b+"\t"+(Double.isNaN(score)?"NA":raw)+"\n");
                emitted++;
            }
        }
        var all=new LinkedHashSet<>(sources);
        all.addAll(targets);
        double min=Double.POSITIVE_INFINITY,max=Double.NEGATIVE_INFINITY;
        for (String name:targets) {
            Expression e=diff.get(name);
            if (sources.contains(name) || e==null || !e.colored()) continue;
            double abs=Math.abs(e.fold); min=Math.min(min,abs); max=Math.max(max,abs);
        }
        long colored=0,unannotated=0,labeled=0;
        try (var out=Files.newBufferedWriter(products.resolve("nodes.tsv"))) {
            out.write("name\tfill\tsize\tlabel\tfont\tlabel_size\n");
            for (String name:all) {
                boolean source=sources.contains(name);
                Expression e=diff.get(name);
                String color=source?"darkred":"grey80";
                double size=source?6:1.5;
                if (!source && e!=null && e.colored()) {
                    color=e.fold>.1?"steelblue1":"darkgreen";
                    size=GgraphGradient.zeroRange(min,max)?3.25:2+2.5*(Math.abs(e.fold)-min)/(max-min);
                    colored++;
                } else if (!source && (e==null || Double.isNaN(e.fold) || Double.isNaN(e.p))) unannotated++;
                boolean label=source || e!=null && e.significant() && Math.abs(e.fold)>=.6;
                if (label) labeled++;
                out.write(name+"\t"+color+"\t"+size+"\t"+(label?name:"")+"\t"+(source?"2\t1.0":"4\t0.6")+"\n");
            }
        }
        var warnings=new ArrayList<String>();
        if (emitted==0) warnings.add("No interactions were selected. Check regulator identifiers, importance and --top.");
        if (missing>0) warnings.add(missing+" selected-regulator rows have missing importance. Ranked selection omits missing scores; --top all preserves them.");
        if (unannotated>0) warnings.add(unannotated+" target-only nodes lack complete expression annotations and retain their default style.");
        return Map.of("input_edges",input,"selected_edges",emitted,"nodes",all.size(),"regulators",sources.size(),
            "colored_targets",colored,"labeled_nodes",labeled,"warnings",warnings);
    }
}
