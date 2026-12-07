/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Numerical outputs of mixer_figures.py combine for a manifest of fit or test replicates. */
final class MixerCombine {
    private static final String UNI_FIELDS="pi nc nc@p9 sig2_beta sig2_zero h2";
    private static final String BI_FIELDS="sig2_zero_T1 sig2_zero_T2 sig2_beta_T1 sig2_beta_T2 h2_T1 h2_T2 rho_zero rho_beta rg pi1 pi2 pi12 pi1u pi2u dice nc1 nc2 nc12 nc1u nc2u nc1@p9 nc2@p9 nc12@p9 nc1u@p9 nc2u@p9 totalpi totalnc totalnc@p9 pi1_over_totalpi pi2_over_totalpi pi12_over_totalpi pi1_over_pi1u pi2_over_pi2u pi12_over_pi1u pi12_over_pi2u pi1u_over_pi2u pi2u_over_pi1u";
    private MixerCombine() { }

    static JsonObject read(Path file) throws IOException {
        try (var reader=FollowupSupport.textReader(file)) {
            return JsonParser.parseReader(reader).getAsJsonObject();
        }
    }

    static JsonObject combine(Path manifest, Map<String,String> hashes, List<String> warnings) throws IOException {
        List<JsonObject> runs=new ArrayList<>();
        Set<Path> known=new HashSet<>();
        int malformed=0;
        try (var reader=FollowupSupport.textReader(manifest)) {
            for (String name; (name=reader.readLine())!=null;) {
                if (name.isBlank()) throw new IllegalArgumentException("Blank replicate path");
                Path path=manifest.toAbsolutePath().getParent().resolve(name).normalize();
                if (!known.add(path)) warnings.add("Repeated replicate path counted again: "+name);
                try {
                    var run=read(path);
                    if (run.size()==0) throw new JsonParseException("empty object");
                    hashes.put(path.toString(),FollowupSupport.hash(path));
                    runs.add(run);
                } catch (NoSuchFileException | JsonParseException | IllegalStateException bad) {
                    if (!(bad instanceof NoSuchFileException)) malformed++;
                    warnings.add("Skipped unreadable replicate "+name+": "+bad.getMessage()+". Restore it and rerun to include it.");
                }
            }
        }
        if (runs.isEmpty() && malformed>0) throw new IllegalArgumentException("No valid replicate JSONs. "+String.join(" ",warnings));
        if (runs.isEmpty()) throw new NoSuchFileException("No readable replicate JSON files from "+manifest);
        var first=runs.get(0);
        String kind=first.get("analysis").getAsString();
        boolean uni=kind.equals("univariate");
        if (!uni && !kind.equals("bivariate")) throw new IllegalArgumentException("Expected a univariate or bivariate analysis");
        List<JsonObject> options=new ArrayList<>(), intervals=new ArrayList<>();
        Set<String> stages=new HashSet<>();
        for (var run:runs) {
            if (!run.get("analysis").getAsString().equals(kind)) throw new IllegalArgumentException("Cannot combine univariate and bivariate runs");
            var opt=MixerArchitecture.object(run,"options");
            options.add(opt); intervals.add(MixerArchitecture.object(run,"ci"));
            if (opt.has("analysis")) stages.add(opt.get("analysis").getAsString());
        }
        if (stages.size()>1) warnings.add("The manifest combines different fitting or testing stages: "+stages+". Check the intended replicate group.");
        var out=new JsonObject();
        out.addProperty("analysis",kind);
        out.add("options",options(options));
        var ci=new JsonObject();
        for (var key:(uni?UNI_FIELDS:BI_FIELDS).split(" ")) {
            List<Double> values=new ArrayList<>();
            for (var data:intervals) if (data.has(key))
                values.add(MixerArchitecture.number(MixerArchitecture.object(data,key),"point_estimate"));
            if (values.isEmpty()) continue;
            ci.add(key,summary(values));
            if (values.size()!=runs.size()) warnings.add(key+" present in "+values.size()+" of "+runs.size()+" replicates.");
            if (key.equals("rho_beta")) {
                for (double value:values) if (Math.abs(value)==1)
                    throw new IllegalArgumentException("Singular shared-effect covariance at rho_beta = "+value+" in original concordance calculation");
                ci.add("fraction_concordant_within_shared",summary(values.stream().map(MixerArchitecture::concordance).toList()));
            }
        }
        if (ci.size()==0) throw new IllegalArgumentException("No MiXeR point estimates in the input replicates");
        out.add("ci",ci);
        out.add("modelselection",selection(runs,uni,out));
        MixerCurves.combine(runs,uni,out);
        return out;
    }

    private static JsonObject options(List<JsonObject> records) {
        var out=new JsonObject();
        for (String key:List.of("totalhet","num_snp","trait1_nval","trait2_nval")) {
            var values=MixerCurves.values(records,key);
            if ((key.equals("totalhet") || key.equals("num_snp")) && values.size()!=records.size())
                throw new IllegalArgumentException("Missing required option "+key);
            if (!values.isEmpty()) out.add(key,MixerCurves.mean(values));
        }
        for (String key:List.of("trait1_file","trait2_file")) {
            var paths=MixerCurves.values(records,key);
            if (paths.stream().distinct().count()>1) throw new IllegalArgumentException("Replicates have different "+key);
            if (!paths.isEmpty()) out.add(key,paths.get(0));
        }
        return out;
    }

    private static JsonObject summary(List<Double> values) {
        var sorted=values.stream().mapToDouble(Double::doubleValue).sorted().toArray();
        int n=sorted.length;
        var out=new JsonObject();
        if (Double.isNaN(sorted[n-1])) {
            for (String key:List.of("mean","median","std","min","max")) out.addProperty(key,Double.NaN);
            return out;
        }
        double mean=Arrays.stream(sorted).average().orElseThrow();
        double variance=Arrays.stream(sorted).map(x->(x-mean)*(x-mean)).average().orElseThrow();
        out.addProperty("mean",mean); out.addProperty("median",n%2==1?sorted[n/2]:(sorted[n/2-1]+sorted[n/2])/2);
        out.addProperty("std",Math.sqrt(variance)); out.addProperty("min",sorted[0]); out.addProperty("max",sorted[n-1]);
        return out;
    }

    private static JsonObject last(JsonObject run,String stages) {
        JsonArray list=run.getAsJsonArray(stages);
        return list==null || list.isEmpty()?null:list.get(list.size()-1).getAsJsonArray().get(1).getAsJsonObject();
    }

    private static JsonObject selection(List<JsonObject> runs,boolean uni,JsonObject combined) {
        var keys=uni?List.of("mixture_vs_inft_AIC","mixture_vs_inft_BIC")
                    :List.of("best_vs_min_AIC","best_vs_min_BIC","best_vs_max_AIC","best_vs_max_BIC");
        double[] sums=new double[keys.size()];
        int included=0;
        var curves=new JsonArray();
        for (var r:runs) {
            var finalFit=last(r,"optimize");
            if (uni) {
                var inf=last(r,"inft_optimize");
                if (inf==null || finalFit==null || !inf.has("AIC") || !inf.has("BIC") || !finalFit.has("AIC") || !finalFit.has("BIC")) continue;
                sums[0]+=MixerArchitecture.number(inf,"AIC")-MixerArchitecture.number(finalFit,"AIC");
                sums[1]+=MixerArchitecture.number(inf,"BIC")-MixerArchitecture.number(finalFit,"BIC");
            } else {
                var brute=MixerCurves.brute(r);
                if (brute==null) continue;
                curves.add(MixerCurves.likelihood(r,brute));
                var costs=brute.getAsJsonArray("Jout");
                double best=MixerArchitecture.number(finalFit,"fun");
                double logN=Math.log(MixerArchitecture.number(r.getAsJsonObject("options"),"sum_weights"));
                double min=2*(costs.get(0).getAsDouble()-best), max=2*(costs.get(costs.size()-1).getAsDouble()-best);
                sums[0]+=min-2; sums[1]+=min-logN; sums[2]+=max-2; sums[3]+=max-logN;
            }
            included++;
        }
        if (!curves.isEmpty()) combined.add("likelihood",curves);
        var result=new JsonObject();
        for (int i=0;i<keys.size();i++)
            result.add(keys.get(i),included==0?JsonNull.INSTANCE:new JsonPrimitive(sums[i]/included));
        return result;
    }
}
