/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Cauchy;
import org.jlinalg.genetics.AllelicSeries0112;

final class AllelicSeriesNative {
    static final String HELP = """
            allelic-series summary --input VARIANTS.tsv --out NEW [--ld LD.tsv]
              Required columns: id, anno, beta, se. Optional column: maf.
              LD is a square TSV with a leading id column and matching variant IDs.
              --weights 1,2,3 --lambda 1,1,1 --pval-weights 0.25,0.25,0.5 --eps 1
              Submit one gene and one trait per fit with consistently oriented effect alleles.
            """;
    private static final Set<String> OPTIONS=Set.of("input","out","ld","weights","lambda","pval-weights","eps");
    private AllelicSeriesNative() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        Map<String,String> options=null;
        try {
            var parsed=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            options=parsed;
            FollowupSupport.transaction(parsed,"allelic-series-summary",(dir,manifest)->{
                var warnings=new LinkedHashSet<String>();
                var data=AllelicSeriesInput.read(parsed);
                double[] weight=vector(parsed,"weights","1,2,3",0);
                double[] lambda=vector(parsed,"lambda","1,1,1",3);
                double[] pWeight=vector(parsed,"pval-weights","0.25,0.25,0.50",3);
                double eps=FollowupSupport.number(parsed,"eps",1);
                if (eps<=0) throw new IllegalArgumentException("--eps must be positive");
                if (Arrays.stream(pWeight).anyMatch(x -> x<0) || Arrays.stream(pWeight).sum()==0)
                    throw new IllegalArgumentException("Use nonnegative combination weights with positive sum");
                int[] annotations=data.anno().clone();
                if (Arrays.stream(annotations).anyMatch(a -> a==0)) {
                    for (int i=0;i<annotations.length;i++) annotations[i]=Math.addExact(annotations[i],1);
                    warnings.add("A zero-based annotation was present. Original COASTSS increases every annotation by one.");
                }
                if (data.maf()!=null && Arrays.stream(data.maf()).anyMatch(x -> x>.5))
                    warnings.add("Some supplied allele frequencies exceed 0.5. We used the supplied values in f(1-f). Verify that effects and LD use the same alleles.");
                double[] unit=new double[weight.length]; Arrays.fill(unit,1);
                var baseline=AllelicSeries0112.burden(annotations,data.beta(),data.se(),data.ld(),unit,"none",eps,1);
                var burden=AllelicSeries0112.burden(annotations,data.beta(),data.se(),data.ld(),weight,"sum",eps,1);
                warnings.addAll(baseline.warnings()); warnings.addAll(burden.warnings());
                if (Arrays.stream(lambda).anyMatch(x -> x<1)) warnings.add("Genomic-control inflation factors below one were reset to one as in COASTSS.");
                var skat=runSkat(data,annotations,weight,eps,warnings);
                double[] p={baseline.pValue(),burden.pValue(),skat==null?Double.NaN:skat.p(),Double.NaN};
                for (int k=0;k<3;k++) p[k]=AllelicSeries0112.genomicControl(Math.max(1,lambda[k]),p[k],1);
                p[3]=omnibus(Arrays.copyOf(p,3),pWeight);
                try (var w=Files.newBufferedWriter(dir.resolve("pvalues.tsv"))) {
                    FollowupSupport.row(w,new String[]{"test","type","pval"});
                    String[] tests={"baseline","sum_count","allelic_skat","omni"},types={"burden","burden","skat","omni"};
                    for (int k=0;k<p.length;k++) FollowupSupport.row(w,new String[]{tests[k],types[k],number(p[k])});
                }
                try (var w=Files.newBufferedWriter(dir.resolve("betas.tsv"))) {
                    FollowupSupport.row(w,new String[]{"test","beta","se"});
                    writeBetas(w,"base",baseline);writeBetas(w,"sum",burden);
                }
                if (skat!=null) {
                    manifest.put("skat_optimal_integral",skat.integration()); manifest.put("skat_bonferroni_cap_used",skat.capped());
                    manifest.put("skat_weighted_covariance_epsilon_added",skat.adjustedCovariance());
                    try(var w=Files.newBufferedWriter(dir.resolve("skat-rho.tsv"))) {
                        FollowupSupport.row(w,new String[]{"rho","score","liu_p","selected_p","tail_method","critical_score"});
                        for(var r:skat.grid()) FollowupSupport.row(w,new String[]{number(r.rho()),number(r.score()),number(r.liuP()),number(r.selectedP()),r.daviesUsed()?"Davies":"Liu",number(r.criticalScore())});
                    }
                }
                var hashes=new LinkedHashMap<String,String>();
                for(String file:List.of("input","ld")) if(parsed.containsKey(file)) hashes.put(file,FollowupSupport.hash(Path.of(parsed.get(file))));
                manifest.put("input_sha256",hashes); manifest.put("variants",annotations.length);
                manifest.put("annotation_categories",weight.length);manifest.put("upstream_releases",List.of("0.1.1.2","0.1.1.5"));
                manifest.put("warnings",List.copyOf(warnings));
                String state=warnings.isEmpty()?"completed":"completed-with-warnings";manifest.put("analysis_status",state);
                status(dir,state,0);
                if(!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# COAST-SS warnings\n\n- "+String.join("\n- ",warnings)+"\n");
                for(String warning:warnings) err.println("COAST-SS WARNING — "+warning);
            });
            out.println("Wrote COAST-SS results to "+parsed.get("out"));
            return 0;
        } catch(Exception error) {
            int exit=error instanceof NoSuchFileException?3:2;
            String state=exit==3?"skipped":"failed";
            String action=exit==3?"Restore the indicated input and use a new output directory."
                    :"Check the variant identifiers, annotation codes, effect sizes, standard errors, LD and weights. Rerun in a new directory.";
            String message=state.toUpperCase(Locale.ROOT)+" ("+exit+"). "+error.getMessage();
            err.println(message+"\n"+action);
            if(options!=null && options.containsKey("out") && !Files.exists(Path.of(options.get("out")))) {
                try { FollowupSupport.transaction(options,"allelic-series-summary",(dir,manifest)->{
                    manifest.put("analysis_status",state); manifest.put("required_action",action); status(dir,state,exit);
                    Files.writeString(dir.resolve("WARNINGS.md"),"# "+message+"\n\n"+action+"\n");
                }); } catch(Exception diagnostic) {err.println("Could not write diagnostics. "+diagnostic.getMessage());}
            }
            return exit;
        }
    }

    private static AllelicSeriesSkat.Fit runSkat(AllelicSeriesInput.Summary data,int[] anno,double[] weights,double eps,Set<String> warnings) {
        try {
            return AllelicSeriesSkat.test(anno,data.beta(),data.se(),data.maf(),data.ld(),weights,eps);
        } catch(ArithmeticException | IllegalArgumentException numerical) {
            warnings.add("Allelic SKAT is unavailable and its p-value is NA. COASTSS combines the available burden tests using their relative weights. Inspect the number of variants, category and frequency weights, and LD. "+numerical.getMessage());
            return null;
        }
    }

    static double omnibus(double[] p,double[] weights) {
        double min=1,max=0,sw=0,z=0;
        for(int i=0;i<p.length;i++) if(!Double.isNaN(p[i])) {
            if(p[i]<0 || p[i]>1) throw new IllegalArgumentException("Component p-value outside [0,1]");
            min=Math.min(min,p[i]); max=Math.max(max,p[i]); sw+=weights[i];
        }
        if(sw==0) throw new IllegalArgumentException("No positive weight on an available component test");
        if(min==0 && max==1) throw new IllegalArgumentException("Original RNOmni cannot combine exact zero and one p-values");
        if(min==0 || max==1) return min==0?0:1;
        for(int i=0;i<p.length;i++) if(!Double.isNaN(p[i])) {
            double q=p[i]<1e-10 ? 1/(p[i]*Math.PI) : Math.tan(Math.PI*(.5-p[i]));
            z+=weights[i]*q;
        }
        z/=sw;
        return z>1e10?(1/z)/Math.PI:Cauchy.cumulative(z,0,1,false,false);
    }

    private static void writeBetas(BufferedWriter w,String label,AllelicSeries0112.BurdenResult r) throws IOException {
        double[] beta=r.beta(),se=r.standardError();
        for(int j=0;j<beta.length;j++) FollowupSupport.row(w,new String[]{label,number(beta[j]),number(se[j])});
    }
    private static void status(Path dir,String status,int code) throws IOException {
        Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code))+"\n");
    }
    private static String number(double x) {return Double.isNaN(x)?"NA":Double.toString(x);}
    private static double[] vector(Map<String,String> opts,String key,String fallback,int length) {
        double[] v=Arrays.stream(opts.getOrDefault(key,fallback).split(",",-1)).mapToDouble(Double::parseDouble).toArray();
        if((length>0 && v.length!=length) || Arrays.stream(v).anyMatch(x->!Double.isFinite(x)))
            throw new IllegalArgumentException("Invalid --"+key+" vector");
        return v;
    }
}
