/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.NicheNetActivity;
import static org.jlinalg.cli.NichenetTables.*;

final class NichenetAnalysis {
    private NichenetAnalysis() {}
    private record Ligand(String name,NicheNetActivity.Scores scores) {}
    private record Response(int[] rows,boolean[] positives) {}
    private static Response response(List<String> background,List<String> genes,Model model,Path dir,
                                     Map<String,Object> manifest,List<String> warnings) throws IOException {
        var positives=new HashSet<>(genes);
        var backgroundSet=new HashSet<>(background);
        long outside=genes.stream().filter(gene->!backgroundSet.contains(gene)).count();
        if(outside>0)warnings.add(outside+" gene-set entries lie outside the supplied background. They enter the source response as positives when modeled. Inspect response.tsv.");
        var rows=new ArrayList<Integer>();int negatives=0,missing=0;
        try(var audit=VariantScoreAnalysis.output(dir,"response.tsv","gene","positive","in_model")) {
            for(int group=0;group<=1;group++) {
                for(String gene:group==0?background:genes) {
                    if(group==0 && positives.contains(gene))continue;
                    Integer row=model.positions().get(gene);
                    audit.printRecord(gene,group,row!=null);
                    if(row==null) {missing++;continue;}
                    rows.add(row);if(group==0)negatives++;
                }
            }
        }
        if(missing>0)warnings.add("Omitted "+missing+" response entries absent from the model. Inspect response.tsv and confirm species and identifiers.");
        manifest.put("matched_response_entries",rows.size());
        manifest.put("matched_positive_entries",rows.size()-negatives);
        manifest.put("matched_negative_entries",negatives);
        if(negatives==0 || rows.size()==negatives)throw new IOException("The model-matched receiver response must contain positives and negatives. Check the gene set, background and species");
        boolean[] labels=new boolean[rows.size()];Arrays.fill(labels,negatives,labels.length,true);
        return new Response(rows.stream().mapToInt(Integer::intValue).toArray(),labels);
    }
    static void activity(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        String metric=o.getOrDefault("rank-by","aupr_corrected");
        if(!Set.of("aupr_corrected","aupr","auroc","pearson").contains(metric))throw new IOException("Unknown rank metric "+metric);
        var genes=list(input(o,"geneset",m));var bg=list(input(o,"background",m));
        var ligands=list(input(o,"ligands",m));
        if(new HashSet<>(ligands).size()!=ligands.size())
            throw new IOException("Candidate ligand names must be unique. Remove repeated names from --ligands");
        var model=model(input(o,"model",m),ligands);
        var response=response(bg,genes,model,dir,m,warnings);
        int nLigands=positiveInt(o,"top-ligands",Integer.MAX_VALUE);
        int nTargets=positiveInt(o,"top-targets",250);
        var ranked=new ArrayList<Ligand>();
        for(String ligand:ligands) {
            double[] weights=model.columns().get(ligand),x=new double[response.rows().length];
            for(int i=0;i<x.length;i++)x[i]=weights[response.rows()[i]];
            var score=NicheNetActivity.score(x,response.positives());
            if(!Double.isFinite(score.pearson()))warnings.add("Constant matched predictions for "+ligand+". Pearson activity is undefined; area metrics remain in activities.tsv.");
            ranked.add(new Ligand(ligand,score));
        }
        // Stable sort, finite scores first. A top-N boundary includes all ties.
        ranked.sort((a,b)->{
            double x=a.scores().metric(metric),y=b.scores().metric(metric);
            if(Double.isNaN(x))return Double.isNaN(y)?0:1;
            return Double.isNaN(y)?-1:Double.compare(y,x);
        });
        int rank=0;double previous=Double.NaN;
        var selected=new ArrayList<String>();
        try(var out=VariantScoreAnalysis.output(dir,"activities.tsv","test_ligand","auroc","aupr","aupr_corrected","pearson","rank")) {
            for(int i=0;i<ranked.size();i++){
                var r=ranked.get(i);var s=r.scores();double v=s.metric(metric);
                if(i==0 || v!=previous)rank=i+1;
                boolean finite=Double.isFinite(v);
                out.printRecord(r.name(),s.auroc(),s.aupr(),s.auprCorrected(),Double.isNaN(s.pearson())?"NA":s.pearson(),finite?rank:"NA");
                if(!o.containsKey("top-ligands") || finite && rank<=nLigands)selected.add(r.name());
                previous=v;
            }
        }
        if(selected.isEmpty())throw new IOException("No finite rank selected a ligand. Inspect the requested metric and model score variation, or omit --top-ligands to retain all candidates");
        m.put("rank_metric",metric);m.put("candidate_ligands",ligands.size());m.put("selected_ligands",selected.size());
        m.put("top_targets",nTargets);
        targetLinks(model,new HashSet<>(genes),selected,nTargets,dir,warnings);
        boolean lr=o.containsKey("lr-network"), r=o.containsKey("receptors"), w=o.containsKey("weighted-lr");
        if(lr || r || w) {
            if(!(lr && r && w))throw new IOException("Provide --lr-network, --weighted-lr and --receptors together to report receptor links");
            receptorLinks(o,m,dir,new HashSet<>(selected),warnings);
        }
    }
    private static int positiveInt(Map<String,String> o,String key,int fallback) throws IOException {
        int n=Integer.parseInt(o.getOrDefault(key,Integer.toString(fallback)));
        if(n<1)throw new IOException("--"+key+" must be positive");return n;
    }
    private static void targetLinks(Model model,Set<String> genes,List<String> ligands,int top,Path dir,List<String> warnings) throws IOException {
        int empty=0;
        try(var out=VariantScoreAnalysis.output(dir,"target-links.tsv","ligand","target","weight")) {
            for(String ligand:ligands) {
                double[] values=model.columns().get(ligand), order=values.clone();Arrays.sort(order);
                double cutoff=order[Math.max(0,order.length-top)];
                boolean found=false;
                for(int i=0;i<values.length;i++) {
                    String gene=model.targets().get(i);
                    if(values[i]>=cutoff && genes.contains(gene)) {
                        out.printRecord(ligand,gene,values[i]);found=true;
                    }
                }
                if(!found) {out.printRecord(ligand,"NA","NA");empty++;}
            }
        }
        if(empty>0)warnings.add(empty+" ligand(s) had no gene-set target above their full-model cutoff. Their target and weight are NA in target-links.tsv.");
    }
    private static void receptorLinks(Map<String,String> o,Map<String,Object> m,Path dir,Set<String> ligands,List<String> warnings) throws IOException {
        var receptors=new HashSet<>(list(input(o,"receptors",m)));
        var edges=new HashSet<Edge>();
        network(input(o,"lr-network",m),false,(edge,w)->{
            if(ligands.contains(edge.from()) && receptors.contains(edge.to()))edges.add(edge);
        });
        int[] matched={0};
        try(var out=VariantScoreAnalysis.output(dir,"receptor-links.tsv","from","to","weight")) {
            network(input(o,"weighted-lr",m),true,(edge,w)->{
                if(edges.contains(edge)) {out.printRecord(edge.from(),edge.to(),w);matched[0]++;}
            });
        }
        m.put("weighted_receptor_links",matched[0]);
        if(matched[0]==0)warnings.add("No weighted receptor link matched the selected ligands and expressed receptors. Check species, identifiers and the supplied networks.");
    }
    static void candidates(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        Set<String> senders=o.containsKey("sender")?new HashSet<>(list(input(o,"sender",m))):null;
        Set<String> receivers=new HashSet<>(list(input(o,"receiver",m)));
        Set<String> enriched=o.containsKey("enriched")?new HashSet<>(list(input(o,"enriched",m))):null;
        Set<String> modeled;
        if(o.containsKey("model")) {
            try(var in=new Rows(input(o,"model",m))) {
                var h=in.header();modeled=new HashSet<>(h.subList(1,h.size()));
            }
        } else modeled=null;
        var result=new LinkedHashSet<String>();var edges=new LinkedHashSet<Edge>();
        try(var out=VariantScoreAnalysis.output(dir,"candidate-links.tsv","from","to")) {
            network(input(o,"lr-network",m),false,(edge,w)->{
                String ligand=edge.from();
                if((senders==null || senders.contains(ligand)) && (enriched==null || enriched.contains(ligand))
                        && (modeled==null || modeled.contains(ligand)) && receivers.contains(edge.to()) && edges.add(edge)) {
                    result.add(ligand);out.printRecord(ligand,edge.to());
                }
            });
        }
        listOutput(dir.resolve("candidates.txt"),new ArrayList<>(result));
        m.put("eligible_ligands",result.size());m.put("distinct_edges",edges.size());
        if(result.isEmpty())warnings.add("No candidate survived the expression and interaction filters. Check species, symbols, and selected populations before scoring.");
    }
}
