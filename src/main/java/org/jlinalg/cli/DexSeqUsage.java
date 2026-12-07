/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.DexSeqTables.*;

/** Isoform fractions and the explicit significance and effect-size screen in P201. */
final class DexSeqUsage {
    private DexSeqUsage() { }
    static void usage(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String kind=choose(o,"abundance","fractions");
        Matrix m=matrix(input(o,kind),true); List<String> samples=m.samples();
        String ref=id(FollowupSupport.required(o,"reference")), test=id(FollowupSupport.required(o,"test"));
        if(ref.equals(test)) throw new IllegalArgumentException("Reference and test conditions must differ");
        Map<String,String> groups=new LinkedHashMap<>();
        try(var r=FollowupSupport.textReader(input(o,"samples"))) {
            Header h=new Header(r.readLine());int i=h.find("sample_id","sampleID"),c=h.find("condition");
            for(String l;(l=r.readLine())!=null;) {
                String[] f=h.row(l);
                if(groups.putIfAbsent(id(f[i]),id(f[c]))!=null) throw new IllegalArgumentException("Duplicate sample "+f[i]);
            }
        }
        if(!new HashSet<>(samples).equals(groups.keySet())) throw new IllegalArgumentException("The expression matrix and metadata must identify the same samples");
        if(!groups.containsValue(ref) || !groups.containsValue(test)) throw new IllegalArgumentException("Both reference and test conditions require samples");
        boolean calculated=kind.equals("abundance");Map<String,double[]> totals=new HashMap<>();
        if(calculated) for(Row r:m.rows()) {
            double[] sum=totals.computeIfAbsent(r.id().gene(),k->new double[samples.size()]);
            for(int j=0;j<sum.length;j++) {
                double x=r.values()[j];
                if(!Double.isFinite(x) || x<0) throw new IllegalArgumentException("Abundances must be finite and nonnegative for "+r.id());
                sum[j]+=x;
            }
        }
        long missing=0;
        try(var out=Files.newBufferedWriter(dir.resolve("fractions.tsv"));var means=Files.newBufferedWriter(dir.resolve("usage.tsv"))) {
            header(out,samples);
            means.write("gene_id\tfeature_id\tcondition_1\tcondition_2\tIF_overall\tIF1\tIF2\tdIF\tn_reference\tn_test\n");
            for(Row row:m.rows()) {
                double[] f=row.values().clone();
                double total=0,a=0,b=0;int n=0,na=0,nb=0;
                for(int j=0;j<f.length;j++) {
                    if(calculated) f[j]=roundR(roundR(f[j]/totals.get(row.id().gene())[j],10000),1000);
                    if(Double.isNaN(f[j])) {missing++;continue;}
                    if(f[j]<0 || f[j]>1) throw new IllegalArgumentException("Supplied fractions must be in [0,1] or missing");
                    total+=f[j];n++;
                    String group=groups.get(samples.get(j));
                    if(group.equals(ref)) {a+=f[j];na++;}
                    if(group.equals(test)) {b+=f[j];nb++;}
                }
                write(out,row.id(),f,false); double if1=a/na,if2=b/nb;
                means.write(String.join("\t",row.id().gene(),row.id().feature(),ref,test,number(total/n),number(if1),
                        number(if2),number(if2-if1),Integer.toString(na),Integer.toString(nb))+"\n");
            }
        }
        if(missing>0) warnings.add(missing+" undefined per-sample fractions were omitted when averaging. Review gene totals and the valid replicate counts in usage.tsv.");
        manifest.put("fraction_source",kind);manifest.put("features",m.rows().size());manifest.put("samples",samples.size());manifest.put("missing_fractions",missing);
    }
    /** R fround compares distances to adjacent representable decimal-grid endpoints. */
    static double roundR(double x,int scale) {
        if(!Double.isFinite(x)) return x;
        double scaled=x*scale, floor=Math.floor(scaled);
        double lower=floor/scale,upper=Math.ceil(scaled)/scale;
        double down=x-lower,up=upper-x;
        return up<down || (up==down && floor%2==1) ? upper : lower;
    }
    private record Key(String gene,String feature,String ref,String test) { }
    private record Switch(Key key,double if1,double if2,double dif,double q) { }
    private record Group(String gene,String ref,String test) { }
    static void switches(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        double alpha=FollowupSupport.number(o,"alpha",0.05),min=FollowupSupport.number(o,"min-dif",0.1);
        if(alpha<0 || alpha>1 || min<0 || min>1) throw new IllegalArgumentException("alpha and min-dif must lie in [0,1]");
        List<Switch> rows=new ArrayList<>();Set<Key> keys=new HashSet<>();Map<Group,Double> minima=new HashMap<>();
        int missingGene=0;
        try(var r=FollowupSupport.textReader(input(o,"results"))) {
            Header h=new Header(r.readLine());
            int g=h.find("gene_id","gene_ref","groupID","Gene name"),f=h.find("feature_id","isoform_id","featureID","Isoform ID");
            int c=h.find("condition_1","Condition 1"),t=h.find("condition_2","Condition 2");
            int a=h.find("IF1"),b=h.find("IF2"),d=h.optional("dIF"),q=h.find("isoform_switch_q_value","Isoform switch q-value","padj");
            for(String l;(l=r.readLine())!=null;) {
                String[] v=h.row(l); String gene=v[g].isBlank()?"NA":v[g]; Key k=new Key(gene,id(v[f]),id(v[c]),id(v[t]));
                if(k.ref.equals(k.test) || !keys.add(k)) throw new IllegalArgumentException("Invalid or duplicate contrast/feature "+k);
                double if1=probability(v[a]),if2=probability(v[b]),padj=probability(v[q]);
                double dif=d<0?if2-if1:value(v[d],true);
                if(dif < -1 || dif > 1) throw new IllegalArgumentException("dIF outside [-1,1] for "+k);
                if(gene.equals("NA")) missingGene++;
                else minima.merge(new Group(gene,k.ref,k.test),Double.isNaN(padj)?1:padj,Math::min);
                rows.add(new Switch(k,if1,if2,dif,padj));
            }
            manifest.put("effect_source",d<0?"IF2 minus IF1":"supplied dIF");
            manifest.put("gene_key_column",h.names.get(g));
        }
        if(rows.isEmpty()) throw new IllegalArgumentException("No transcript results in input");
        int passed=0,missing=0,boundary=0;
        try(var w=Files.newBufferedWriter(dir.resolve("switches.tsv"))) {
            w.write("gene_id\tfeature_id\tcondition_1\tcondition_2\tIF1\tIF2\tdIF\tdIF_from_means\tisoform_switch_q_value\tminimum_supplied_q_for_gene_in_contrast\tdirection\tpasses_strict_screen\n");
            for(Switch s:rows) {
                Key k=s.key;boolean valid=Double.isFinite(s.q) && Double.isFinite(s.dif);
                boolean keep=valid && s.q<alpha && Math.abs(s.dif)>min;
                if(keep) passed++;if(!valid) missing++;if(Math.abs(s.dif)==min || s.q==alpha) boundary++;
                double geneQ=minima.getOrDefault(new Group(k.gene,k.ref,k.test),Double.NaN);
                String direction=Double.isNaN(s.dif)?"NA":s.dif>0?"up":s.dif<0?"down":"unchanged";
                w.write(String.join("\t",k.gene,k.feature,k.ref,k.test,number(s.if1),number(s.if2),number(s.dif),
                        number(s.if2-s.if1),number(s.q),number(geneQ),direction,valid?Boolean.toString(keep):"NA")+"\n");
            }
        }
        if(boundary>0) warnings.add(boundary+" rows lie on a strict cutoff. For rounded publication tables, compare with the original unrounded estimates if available.");
        if(missing>0) warnings.add(missing+" rows have missing q values or dIF. Their screen result is NA.");
        if(missingGene>0) warnings.add(missingGene+" rows lack a gene identifier. Their gene-level minimum is NA; provide a stable gene ID to group them.");
        manifest.put("input_rows",rows.size());manifest.put("passed",passed);manifest.put("boundary_rows",boundary);manifest.put("untestable_rows",missing);
    }
}
