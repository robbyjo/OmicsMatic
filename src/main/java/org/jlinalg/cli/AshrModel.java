/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class AshrModel {
    record Effect(String id, double beta, double se) {
        boolean included() { return Double.isFinite(beta) && Double.isFinite(se) && se>0; }
    }
    record Prior(AshrComponent[] components, double[] weights) { }

    private AshrModel() { }

    static List<Effect> effects(Path path) throws IOException {
        var out=new ArrayList<Effect>(); var seen=new HashSet<String>();
        try (var r=FollowupSupport.textReader(path)) {
            var h=header(r,path); int id=column(h,"id"), x=column(h,"betahat"), s=column(h,"sebetahat");
            long line=1;
            for (String raw; (raw=r.readLine())!=null;) {
                line++;
                if (raw.isBlank()) continue;
                List<String> v=DelimitedData.parse(raw,'\t',line,path);
                if (v.size()!=h.size()) throw new IOException("Unexpected table width at line "+line);
                String name=v.get(id);
                if (name.isBlank() || !seen.add(name)) throw new IOException("Missing or duplicate id at line "+line);
                double beta=number(v.get(x)), se=number(v.get(s));
                if (se<0 || (Double.isInfinite(beta) && se>0 && Double.isFinite(se)))
                    throw new IOException("Invalid effect or standard error at "+name);
                out.add(new Effect(name,beta,se));
            }
        }
        if (out.isEmpty()) throw new IOException("Empty effect table");
        return out;
    }

    static Prior readPrior(Path path) throws IOException {
        var comps=new ArrayList<AshrComponent>(); var weights=new ArrayList<Double>();
        try (var r=FollowupSupport.textReader(path)) {
            var h=header(r,path); int n=column(h,"component"), w=column(h,"weight");
            boolean normal=h.contains("sd")||h.contains("mean");
            if (normal && (h.contains("a") || h.contains("b"))) throw new IOException("Ambiguous prior family");
            int a=column(h,normal?"mean":"a"), b=column(h,normal?"sd":"b");
            long line=1; var seen=new HashSet<String>();
            for (String raw;(raw=r.readLine())!=null;) {
                line++;
                if (raw.isBlank()) continue;
                var v=DelimitedData.parse(raw,'\t',line,path);
                if (v.size()!=h.size()) throw new IOException("Unexpected prior width at line "+line);
                if (!seen.add(v.get(n))) throw new IOException("Duplicate prior component "+v.get(n));
                comps.add(new AshrComponent(v.get(n),normal,number(v.get(a)),number(v.get(b))));
                double weight=number(v.get(w));
                if (!(weight>=0 && Double.isFinite(weight))) throw new IOException("Invalid prior weight at line "+line);
                weights.add(weight);
            }
        }
        double[] pi=weights.stream().mapToDouble(Double::doubleValue).toArray();
        double sum=Arrays.stream(pi).sum();
        if (Math.abs(sum-1)>1e-7) throw new IOException("Fixed prior weights must sum to one, observed "+sum);
        for (int j=0;j<pi.length;j++) pi[j]/=sum;
        return new Prior(comps.toArray(AshrComponent[]::new),pi);
    }

    static Prior fit(List<Effect> effects,Map<String,String> opts,Map<String,Object> manifest) {
        String family=opts.getOrDefault("family","uniform"), method=opts.getOrDefault("method","fdr");
        if (!Set.of("uniform","normal","halfuniform","+uniform","-uniform").contains(family))
            throw new IllegalArgumentException("Unknown prior family; use ashr original for other likelihoods or components");
        if (!Set.of("fdr","shrink").contains(method)) throw new IllegalArgumentException("Use --method fdr or shrink");
        double mode=FollowupSupport.number(opts,"mode",0);
        var used=effects.stream().filter(Effect::included).toList();
        if (used.isEmpty()) throw new IllegalArgumentException("No finite effects with a positive finite standard error for mixture fitting");
        double[] scales=grid(used,opts,mode);
        boolean atom=method.equals("fdr");
        double nullweight=FollowupSupport.number(opts,"nullweight",atom?10:1);
        if (nullweight<1 || (!atom && nullweight!=1)) throw new IllegalArgumentException("Use nullweight >=1 with fdr or 1 with shrink");
        var c=new ArrayList<AshrComponent>();
        boolean normal=family.equals("normal");
        if (atom) add(c,normal,mode,normal?0:mode);
        if (family.equals("halfuniform")) {
            for (double s:scales) add(c,false,mode-s,mode);
            for (double s:scales) add(c,false,mode,mode+s);
        } else for (double s:scales) {
            if (normal) add(c,true,mode,s);
            else add(c,false,family.equals("+uniform")?mode:mode-s,family.equals("-uniform")?mode:mode+s);
        }
        var comps=c.toArray(AshrComponent[]::new);
        double[][] l=new double[used.size()][comps.length];
        for (int i=0;i<l.length;i++) {
            var e=used.get(i); double max=Double.NEGATIVE_INFINITY;
            for (int j=0;j<comps.length;j++) {
                l[i][j]=comps[j].logLikelihood(e.beta,e.se);max=Math.max(max,l[i][j]);
            }
            if (!Double.isFinite(max)) throw new IllegalArgumentException("No finite component likelihood for "+e.id);
            for (int j=0;j<comps.length;j++) l[i][j]=Math.exp(l[i][j]-max);
        }
        var fit=AshrSqp.fit(l,0,nullweight,FollowupSupport.integer(opts,"max-iterations",1000,1,Integer.MAX_VALUE));
        manifest.put("optimizer","mixture SQP"); manifest.put("sqp_iterations",fit.iterations());
        manifest.put("sqp_dual_residual",fit.residual()); manifest.put("likelihood_rank",fit.likelihoodRank());
        manifest.put("mixture_family",family); manifest.put("prior_method",method); manifest.put("nullweight",nullweight);
        return new Prior(comps,fit.weights());
    }

    private static void add(List<AshrComponent> c,boolean normal,double a,double b) {
        c.add(new AshrComponent(Integer.toString(c.size()+1),normal,a,b));
    }

    private static double[] grid(List<Effect> obs,Map<String,String> opts,double mode) {
        if (opts.containsKey("mixsd")) {
            double[] s=Arrays.stream(opts.get("mixsd").split(",",-1)).mapToDouble(Double::parseDouble).toArray();
            var uniq=new HashSet<Double>();
            for (double v:s) if (!(v>0 && Double.isFinite(v)) || !uniq.add(v))
                throw new IllegalArgumentException("--mixsd requires distinct positive finite widths; fdr adds its point mass");
            return s;
        }
        double mult=FollowupSupport.number(opts,"gridmult",Math.sqrt(2));
        if (mult<=1) throw new IllegalArgumentException("--gridmult must be greater than one");
        double min=Double.POSITIVE_INFINITY, diff=0;
        for (Effect e:obs) {
            min=Math.min(min,e.se/10);
            diff=Math.max(diff,(e.beta-mode)*(e.beta-mode)-e.se*e.se);
        }
        double max=diff==0?8*min:2*Math.sqrt(diff);
        double n=Math.ceil(Math.log(max/min)/Math.log(mult));
        if (!Double.isFinite(n) || Math.abs(n)>=Integer.MAX_VALUE-1)
            throw new IllegalArgumentException("Scale grid cannot be represented; specify --mixsd");
        int exponent=-(int)n, step=exponent<=0?1:-1;
        double[] v=new double[Math.abs(exponent)+1];
        for (int i=0;i<v.length;i++,exponent+=step) v[i]=max*Math.pow(mult,exponent);
        return v;
    }

    static void writePrior(Path path,Prior p) throws IOException {
        try (var out=Files.newBufferedWriter(path)) {
            boolean normal=p.components[0].normal();
            FollowupSupport.row(out,new String[]{"component","weight",normal?"mean":"a",normal?"sd":"b"});
            for (int j=0;j<p.weights.length;j++) {
                var c=p.components[j];
                FollowupSupport.row(out,new String[]{c.name(),str(p.weights[j]),str(c.first()),str(c.second())});
            }
        }
    }

    private static List<String> header(BufferedReader r,Path path) throws IOException {
        String first=r.readLine();
        if (first==null) throw new IOException("Empty table: "+path);
        if (first.startsWith("\uFEFF")) first=first.substring(1);
        List<String> h=DelimitedData.parse(first,'\t',1,path);
        if (new HashSet<>(h).size()!=h.size()) throw new IOException("Duplicate table header in "+path);
        return h;
    }
    private static int column(List<String> h,String name) throws IOException {
        int i=h.indexOf(name); if (i<0) throw new IOException("Missing column "+name); return i;
    }
    private static double number(String t) {
        return switch(t.strip().toLowerCase(Locale.ROOT)) {
            case "","na","nan" -> Double.NaN;
            case "inf","+inf","infinity","+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf","-infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(t);
        };
    }
    static String str(double x) {
        if (Double.isNaN(x)) return "NA";
        if (Double.isInfinite(x)) return x>0?"Inf":"-Inf";
        return Double.toString(x);
    }
}
