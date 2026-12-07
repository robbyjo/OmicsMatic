/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.DexSeqTables.Header;

final class StaarScoreInputs {
    private StaarScoreInputs() {}
    private record Variant(String id,double score,double maf,int mac,double[] phred) {}
    static void run(Map<String,String> o, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String model=o.getOrDefault("model","gaussian");
        if (!Set.of("gaussian","binomial","mixed").contains(model)) throw new IllegalArgumentException("Use --model gaussian, binomial or mixed");
        if (!model.equals("gaussian") && o.containsKey("residual-df")) throw new IllegalArgumentException("--residual-df applies only to an unrelated Gaussian model");
        int df=model.equals("gaussian") ? Integer.parseInt(FollowupSupport.required(o,"residual-df")) : 0;
        if (model.equals("gaussian") && df<2) throw new IllegalArgumentException("Gaussian residual df must be at least two");
        double cutoff=FollowupSupport.finite(o.getOrDefault("rare-maf","0.01"),"rare-maf");
        if (cutoff<=0 || cutoff>1) throw new IllegalArgumentException("Specify a positive --rare-maf at most 1 (strict upper bound)");
        int min=Integer.parseInt(o.getOrDefault("min-variants","2"));
        if (min<2) throw new IllegalArgumentException("Supply at least two eligible variants");
        var set=new StaarComponents.SetId(o.getOrDefault("gene","set"),o.getOrDefault("mask","all"));
        List<Variant> eligible=new ArrayList<>();
        Set<String> all=new HashSet<>();
        List<String> annotations;
        try (var r=FollowupSupport.textReader(DexSeqTables.input(o,"scores")); var w=Files.newBufferedWriter(out.resolve("eligibility.tsv"))) {
            Header h=new Header(r.readLine());
            int id=h.find("variant_id"), s=h.find("score"), m=h.find("maf"), c=h.find("mac");
            annotations=h.names.stream().filter(x->!Set.of("variant_id","score","maf","mac").contains(x)).toList();
            if (annotations.stream().anyMatch(String::isBlank)) throw new IllegalArgumentException("Blank PHRED annotation header");
            int[] cols=annotations.stream().mapToInt(h::find).toArray();
            w.write("variant_id\tmaf\teligible\n");
            for (String line;(line=r.readLine())!=null;) {
                String[] f=h.row(line); String key=f[id];
                if (key.isBlank() || !all.add(key)) throw new IllegalArgumentException("Empty or duplicate variant ID "+key);
                double maf=FollowupSupport.finite(f[m],"maf");
                if (maf<0 || maf>0.5) throw new IllegalArgumentException("Use minor-allele frequencies between 0 and 0.5 for "+key);
                boolean keep=maf>0 && maf<cutoff;
                w.write(key+"\t"+maf+"\t"+keep+"\n");
                if (!keep) continue;
                int mac=Integer.parseInt(f[c]);
                if (mac<0) throw new IllegalArgumentException("Negative rounded MAC for "+key);
                double[] phred=new double[cols.length];
                for (int i=0;i<cols.length;i++) {
                    phred[i]=FollowupSupport.finite(f[cols[i]],annotations.get(i));
                    if (phred[i]<0) throw new IllegalArgumentException("Negative PHRED score for "+key);
                }
                eligible.add(new Variant(key,FollowupSupport.finite(f[s],"score"),maf,mac,phred));
            }
        }
        if (eligible.size()<min) throw new IllegalArgumentException("Only "+eligible.size()+" variants satisfy 0 < MAF < "+cutoff+"; minimum "+min);
        double[][] covariance=covariance(DexSeqTables.input(o,"covariance"),all,eligible);
        double[] score=eligible.stream().mapToDouble(Variant::score).toArray();
        double[] maf=eligible.stream().mapToDouble(Variant::maf).toArray();
        int[] mac=eligible.stream().mapToInt(Variant::mac).toArray();
        double[][] ps=new double[6][1+annotations.size()];
        int fallbacks=0;
        try (var w=Files.newBufferedWriter(out.resolve("weights.tsv"))) {
            w.write("variant_id\tbeta_weight\tannotation\trole\tburden_weight\tskat_weight\tacat_weight\n");
            for (int a=-1;a<annotations.size();a++) {
                final int col=a;
                double[] phred=a<0 ? null : eligible.stream().mapToDouble(v->v.phred[col]).toArray();
                String label=a<0 ? "\tbaseline" : annotations.get(a)+"\tannotation";
                for (int b=0;b<2;b++) {
                    var weights=StaarScoreTest.weights(maf,phred,b);
                    var test=StaarScoreTest.test(score,covariance,mac,weights,df);
                    ps[b][a+1]=test.skat(); ps[b+2][a+1]=test.burden(); ps[b+4][a+1]=test.acatV();
                    if (test.momentFallback()) fallbacks++;
                    for (int j=0;j<eligible.size();j++) w.write(eligible.get(j).id+"\t"+StaarScoreTest.BETA[b]+"\t"+label+"\t"+weights.burden()[j]+"\t"+weights.skat()[j]+"\t"+weights.acat()[j]+"\n");
                }
            }
        }
        try (var writer=Files.newBufferedWriter(out.resolve("omnibus.tsv"))) {
            StaarComponents.header(writer); StaarComponents.omnibus(writer,set,ps,warnings);
        }
        StaarComponents.output(out.resolve("components.tsv"),set,annotations,ps);
        manifest.put("model",model); manifest.put("residual_df",df);
        manifest.put("variants_supplied",all.size()); manifest.put("rare_variants",eligible.size());
        manifest.put("maf_upper_bound_exclusive",cutoff); manifest.put("skat_moment_fallbacks",fallbacks);
    }

    private static double[][] covariance(Path path,Set<String> all,List<Variant> selected) throws IOException {
        int n=selected.size();
        Map<String,Integer> idx=new HashMap<>();
        for (int i=0;i<n;i++) idx.put(selected.get(i).id,i);
        try (var r=FollowupSupport.textReader(path)) {
            Header h=new Header(r.readLine());
            if (h.find("variant_id")!=0 || !new HashSet<>(h.names.subList(1,h.names.size())).equals(all))
                throw new IllegalArgumentException("Covariance column labels must match every supplied score ID");
            int[] cols=selected.stream().mapToInt(x->h.find(x.id)).toArray();
            double[][] v=new double[n][n]; Set<String> seen=new HashSet<>();
            for (String line;(line=r.readLine())!=null;) {
                String[] f=h.row(line);
                if (!all.contains(f[0]) || !seen.add(f[0])) throw new IllegalArgumentException("Unexpected or repeated covariance row "+f[0]);
                Integer i=idx.get(f[0]);
                if (i==null) continue;
                for (int j=0;j<n;j++) v[i][j]=FollowupSupport.finite(f[cols[j]],"score covariance");
            }
            if (!seen.equals(all)) throw new IllegalArgumentException("Covariance is missing variant rows");
            for (int i=0;i<n;i++) {
                if (v[i][i]<0) throw new IllegalArgumentException("Negative score variance for "+selected.get(i).id);
                for (int j=0;j<i;j++) {
                    double scale=Math.max(Math.abs(v[i][j]),Math.abs(v[j][i]));
                    if (Math.abs(v[i][j]-v[j][i])>1e-12*Math.max(1,scale)) throw new IllegalArgumentException("Asymmetric score covariance for "+selected.get(i).id+" and "+selected.get(j).id);
                    v[i][j]=v[j][i]=(v[i][j]+v[j][i])/2;
                }
            }
            return v;
        }
    }
}
