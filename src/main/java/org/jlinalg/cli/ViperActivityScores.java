/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.Normal;

/** Three-tail analytic rank enrichment for a signed human gene-regulatory network. */
final class ViperActivityScores {
    private ViperActivityScores() {}
    private record Indexed(int gene, double mode, double weight) {}
    record Scores(Map<String,double[]> es, Map<String,double[]> nes) {}

    static Scores network(ViperActivityInput.Expression data, double[][] signatures,
                          ViperActivityInput.Network network, int minsize, boolean filter, boolean adaptive,
                          List<String> warnings) throws IOException {
        var networkGenes=new HashSet<>(network.regulons().keySet());
        network.regulons().values().forEach(edges -> edges.forEach(e -> networkGenes.add(e.target())));
        var index=new HashMap<String,Integer>();
        var rows=new ArrayList<double[]>();
        for (int g=0; g<data.genes().size(); g++) {
            String gene=data.genes().get(g);
            if (!filter || networkGenes.contains(gene)) {
                index.put(gene, rows.size());
                rows.add(signatures[g]);
            }
        }
        var regulons=new LinkedHashMap<String,List<Indexed>>();
        Set<Integer> targets=new HashSet<>();
        for (var entry:network.regulons().entrySet()) {
            List<Indexed> covered=new ArrayList<>();
            for (var edge:entry.getValue()) {
                Integer pos=index.get(edge.target());
                if (pos!=null) covered.add(new Indexed(pos,edge.mode(),edge.weight()));
            }
            double maxWeight=covered.stream().mapToDouble(Indexed::weight).max().orElse(0);
            double size=covered.size();
            if (adaptive) {
                size=0;
                for (var edge:covered) size+=Math.pow(edge.weight()/maxWeight,2);
            }
            if (covered.isEmpty() || !(size>=minsize)) continue;
            regulons.put(entry.getKey(),covered);
            covered.forEach(e -> targets.add(e.gene()));
        }
        if (regulons.isEmpty()) throw new IOException("No regulons in "+network.name()+" passed overlap and --minsize. Check gene identifiers, target confidence and the threshold.");
        if (regulons.size()!=network.regulons().size()) warnings.add((network.regulons().size()-regulons.size())
                +" regulons omitted in "+network.name()+" after target overlap and size filtering. Review gene IDs and --minsize.");
        int columns=data.samples().size();
        double[][] ranks=new double[columns][];
        double[] extreme=new double[columns];
        boolean missing=false;
        for (int sample=0; sample<columns; sample++) {
            double[] values=new double[rows.size()];
            int count=0;
            for (int j=0; j<rows.size(); j++) {
                values[j]=rows.get(j)[sample];
                if (!Double.isNaN(values[j])) count++;
            }
            missing |= count<values.length;
            double[] r=ViperActivitySignature.ranks(values,false);
            for (int j=0; j<r.length; j++) {
                r[j]/=count+1;
                if (!Double.isNaN(r[j])) extreme[sample]=Math.max(extreme[sample],Math.abs(2*r[j]-1));
            }
            ranks[sample]=r;
        }
        // Small complete matrices use one global extreme. Missing scores and larger
        // target universes normalize the unsigned tail separately in each sample.
        boolean perSample=missing || targets.size()>1000;
        double globalExtreme=Arrays.stream(extreme).max().orElse(0);
        var es=new LinkedHashMap<String,double[]>();
        var nes=new LinkedHashMap<String,double[]>();
        regulons.keySet().forEach(id -> {es.put(id,new double[columns]); nes.put(id,new double[columns]);});
        int undefined=0;
        for (int s=0; s<columns; s++) {
            double[] signed=ranks[s], unsigned=new double[signed.length];
            double offset=(1-(perSample?extreme[s]:globalExtreme))/2;
            for (int j:targets) {
                double p=signed[j];
                unsigned[j]=Normal.quantile(Math.abs(2*p-1)+offset,0,1,true,false);
                signed[j]=Normal.quantile(p,0,1,true,false);
            }
            for (var reg:regulons.entrySet()) {
                double d=0,u=0,sum=0,squares=0,max=0;
                for (var edge:reg.getValue()) {
                    int g=edge.gene();
                    if (Double.isNaN(signed[g])) continue;
                    double weight=edge.weight(), mode=edge.mode();
                    d+=weight*mode*signed[g];
                    u+=weight*(1-Math.abs(mode))*unsigned[g];
                    sum+=weight;
                    squares+=weight*weight;
                    max=Math.max(max,weight);
                }
                double raw=(d<0?-1:1)*(Math.abs(d)+Math.max(0,u))/sum;
                double score=raw*(Math.sqrt(squares)/max);
                es.get(reg.getKey())[s]=raw;
                nes.get(reg.getKey())[s]=score;
                if (!Double.isFinite(score)) undefined++;
            }
        }
        if (undefined>0) warnings.add(undefined+" undefined activities in "+network.name()+". Inspect missing expression and zero target likelihoods.");
        return new Scores(es,nes);
    }

    static Map<String,double[]> integrate(List<Scores> networks, int columns, double[] mvws, List<String> warnings) {
        var result=new LinkedHashMap<String,double[]>();
        for (var net:networks) net.nes().keySet().forEach(reg -> result.computeIfAbsent(reg,k -> new double[columns]));
        int zeroWeight=0;
        for (var row:result.entrySet()) for (int s=0; s<columns; s++) {
            double numerator=0, denominator=0;
            for (var net:networks) {
                double[] values=net.nes().get(row.getKey());
                double z=values==null || Double.isNaN(values[s]) ? 0 : values[s];
                double weight;
                if (mvws.length==1) weight=Math.pow(Math.abs(z),mvws[0]);
                else weight=1.0/(1.0+Math.exp(-mvws[1]*(Math.abs(z)-mvws[0])));
                numerator+=z*weight;
                denominator+=weight;
            }
            row.getValue()[s]=numerator/denominator;
            if (denominator==0) zeroWeight++;
        }
        if (zeroWeight>0) warnings.add(zeroWeight+" metaVIPER scores have zero combined network weight. Inspect individual network coverage or --mvws.");
        return result;
    }
}
