/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

public final class ScDistGenesCli {
    private ScDistGenesCli() {}
    public static final String HELP = """
        scdist dist-genes --genes genes.tsv --cluster NAME [--num-genes 5]
              [--gene-names names.tsv] [--second-level LEVEL] --out NEW
        Reads cluster, gene, beta.hat from signed gene projections. Writes genes.tsv
        with stable ranks, original plot colors and labels. A one-column gene-name
        TSV overrides plot labels by position. --second-level names the second
        model factor level used in the original lower/higher endpoint annotations.
        """;
    private record Effect(String gene, double beta) {}

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts=FollowupSupport.options(args,Set.of("genes","cluster","num-genes","gene-names","second-level","out"));
            return VariantScoreAnalysis.execute("scdist","dist-genes",opts,out,err,(work,manifest,warnings) -> {
                String cluster=FollowupSupport.required(opts,"cluster");
                Path input=Path.of(FollowupSupport.required(opts,"genes"));
                int requested=Integer.parseInt(opts.getOrDefault("num-genes","5"));
                if (requested<0) throw new IOException("num-genes must be nonnegative");
                List<Effect> effects=new ArrayList<>();
                var seen=new HashSet<String>();
                ScDistNativeCli.read(input,List.of("cluster","gene","beta.hat"),v -> {
                    if (!v[0].equals(cluster)) return;
                    if (v[1].isBlank() || !seen.add(v[1])) throw new IllegalArgumentException("Missing or duplicate gene for "+cluster);
                    double beta=Double.parseDouble(v[2]);
                    if (!Double.isFinite(beta)) throw new IllegalArgumentException("Expected finite signed beta.hat for "+v[1]);
                    effects.add(new Effect(v[1],beta));
                });
                if (effects.isEmpty()) throw new IOException("No gene effects found for cluster "+cluster);
                List<String> labels=effects.stream().map(Effect::gene).toList();
                if (opts.containsKey("gene-names")) {
                    Path file=Path.of(opts.get("gene-names"));
                    var names=new ArrayList<String>();
                    ScDistNativeCli.read(file,List.of("gene"),v -> names.add(v[0]));
                    if (names.isEmpty()) throw new IOException("Empty gene-name vector");
                    labels=names;
                    if (labels.size()!=effects.size()) warnings.add("The original positional plot-label vector is recycled or truncated to the number of gene effects.");
                    manifest.put("gene_names_sha256",FollowupSupport.hash(file));
                }
                if (requested==0) warnings.add("The historical R expression 1:0 selects the first position in each tail.");
                int top=Math.min(effects.size(),Math.max(requested,1));
                int[] low=ranks(effects,false), high=ranks(effects,true);
                try (var t=VariantScoreAnalysis.output(work,"genes.tsv","cluster","gene","beta.hat","ascending_rank","descending_rank","color","label")) {
                    for (int i=0;i<effects.size();i++) {
                        // The release assigns "down" last where tails overlap.
                        String color=high[i]<=top ? "down" : low[i]<=top ? "up" : "normal";
                        String label=high[i]<=top || low[i]<=top ? labels.get(i%labels.size()) : "";
                        Effect obs=effects.get(i);
                        t.printRecord(cluster,obs.gene,obs.beta,low[i],high[i],color,label);
                    }
                }
                if (opts.containsKey("second-level")) {
                    String level=FollowupSupport.required(opts,"second-level");
                    var range=effects.stream().mapToDouble(Effect::beta).summaryStatistics();
                    double pad=.1*(range.getMax()-range.getMin());
                    if (!Double.isFinite(pad)) throw new IOException("Nonfinite plot annotation span");
                    try (var marks=VariantScoreAnalysis.output(work,"annotations.tsv","side","label","x","y","hjust")) {
                        marks.printRecord("low","Lower in "+level,.5,range.getMin()-pad,0);
                        marks.printRecord("high","Higher in "+level,.5,range.getMax()+pad,1);
                    }
                }
                manifest.put("genes_sha256",FollowupSupport.hash(input));
                manifest.put("cluster",cluster);manifest.put("num_genes",requested);
                manifest.put("genes",effects.size());manifest.put("upstream","scDist v1.1.5 distGenes");
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See scdist dist-genes --help.");
            return 2;
        }
    }

    private static int[] ranks(List<Effect> effects, boolean descending) {
        Integer[] order=new Integer[effects.size()];
        Arrays.setAll(order,i -> i);
        // Object sort is stable. R order treats signed zeros as equal.
        Arrays.sort(order,(i,j) -> {
            double a=effects.get(i).beta,b=effects.get(j).beta;
            int comparison=a<b ? -1 : a>b ? 1 : 0;
            return descending ? -comparison : comparison;
        });
        int[] ranks=new int[order.length];
        for (int i=0;i<order.length;i++) ranks[order[i]]=i+1;
        return ranks;
    }
}
