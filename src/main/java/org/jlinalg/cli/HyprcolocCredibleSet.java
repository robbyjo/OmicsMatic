/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

final class HyprcolocCredibleSet {
    private HyprcolocCredibleSet() {}
    static final Set<String> OPTIONS=Set.of("scores","threshold","out");
    static final String HELP="""
            hyprcoloc credible-set --scores FILE.tsv[.gz] [--threshold 0.95] --out NEW
              Uses fitted SNP probabilities or an R002 score table. Reports sets with insufficient supplied mass.
            """;
    private record Cluster(String locus,String iteration) {}
    private record Score(String variant,double probability) {}
    private static final class Group {
        final Set<String> variants=new HashSet<>();
        final List<Score> scores=new ArrayList<>();
    }
    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path file=Path.of(FollowupSupport.required(opts,"scores"));
        double threshold=FollowupSupport.number(opts,"threshold",0.95);
        if(!Double.isFinite(threshold) || threshold<=0 || threshold>1) throw new IOException("Set --threshold in (0,1]");
        String digest=FollowupSupport.hash(file);
        var groups=new LinkedHashMap<Cluster,Group>();
        try(var input=FollowupSupport.textReader(file);var parser=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(input)) {
            var h=parser.getHeaderNames();
            if(new HashSet<>(h).size()!=h.size())throw new IOException("Duplicate score table headers");
            boolean fitted=h.containsAll(List.of("iteration","variant","probability"));
            String iteration=fitted?"iteration":"ColocalizedCluster";
            String variant=fitted?"variant":h.contains("snp")?"snp":"snps";
            String probability=fitted?"probability":h.contains("FinemapPr")?"FinemapPr":"FinemappingPr";
            if(!h.containsAll(List.of(iteration,variant,probability)) || (!fitted && !h.contains("Locus")))
                throw new IOException("Supply a fitted SNP score table or R002 gene-wise score table with Locus");
            for(var row:parser) {
                if(row.size()!=h.size()) throw new IOException("Malformed score row "+row.getRecordNumber());
                String id=row.get(variant),cluster=row.get(iteration),locus=h.contains("Locus")?row.get("Locus"):".";
                if(id.isBlank() || cluster.isBlank() || locus.isBlank()) throw new IOException("Missing variant, iteration or locus");
                double p=Double.parseDouble(row.get(probability));
                if(!Double.isFinite(p) || p<0 || p>1) throw new IOException("Invalid SNP probability for "+id);
                var g=groups.computeIfAbsent(new Cluster(locus,cluster),k->new Group());
                if(!g.variants.add(id)) throw new IOException("Duplicate SNP "+id+" for "+locus+" / "+cluster);
                g.scores.add(new Score(id,p));
            }
        }
        int incomplete=0;
        try(var members=VariantScoreAnalysis.output(out,"credible-sets.tsv","locus","iteration","rank","variant","probability","cumulative");
            var summary=VariantScoreAnalysis.output(out,"clusters.tsv","locus","iteration","scores_supplied","selected","selected_mass","supplied_mass","reached_threshold")) {
            for(var item:groups.entrySet()) {
                var key=item.getKey();var scores=item.getValue().scores;
                scores.sort(Comparator.comparingDouble(Score::probability).reversed());
                double sum=0,correction=0,selectedMass=0;int selected=0;
                for(var score:scores) {
                    boolean keep=sum<threshold;
                    double y=score.probability-correction, next=sum+y;
                    correction=(next-sum)-y;sum=next;
                    if(keep) {
                        selected++;selectedMass=sum;
                        members.printRecord(key.locus,key.iteration,selected,score.variant,score.probability,sum);
                    }
                }
                if(sum>1+1e-8) throw new IOException("SNP probabilities exceed one in "+key);
                boolean reached=selectedMass>=threshold;
                if(!reached) incomplete++;
                summary.printRecord(key.locus,key.iteration,scores.size(),selected,selectedMass,sum,reached);
            }
        }
        if(groups.isEmpty()) warnings.add("No SNP-score clusters were supplied. No credible set could be calculated.");
        if(incomplete>0) warnings.add(incomplete+" cluster(s) lack sufficient supplied probability mass. Restore full upstream scores to assess the requested threshold.");
        if(!digest.equals(FollowupSupport.hash(file))) throw new IOException("Score input changed during calculation");
        manifest.put("scores_sha256",digest);manifest.put("threshold",threshold);manifest.put("groups",groups.size());
        manifest.put("groups_below_threshold",incomplete);manifest.put("equal_score_order","input order");
    }
}
