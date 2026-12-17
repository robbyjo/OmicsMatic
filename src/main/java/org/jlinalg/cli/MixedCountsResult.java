/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Admit only requested, complete result tables from the packaged worker. */
final class MixedCountsResult {
    private MixedCountsResult() {}
    private static final Set<String> NONNUMERIC=Set.of("term","id","model","group","factor","stratum",
            "level","contrast","test","package","version");

    static List<List<String>> read(Path path,String header) throws IOException {
        var expected=List.of(header.split(" "));
        var values=new ArrayList<List<String>>();
        try (var in=open(path)) {
            require(in.getHeaderNames().equals(expected),"Unexpected "+path.getFileName()+" header");
            for (var row:in) {
                require(row.isConsistent(),"Inconsistent result row in "+path.getFileName());
                for (String name:expected) {
                    if (name.equals("stratum")) continue;
                    String value=field(row,name);
                    if (NONNUMERIC.contains(name) || name.equals("df") && value.equals("Inf")) continue;
                    double x=number(value,name);
                    switch (name) {
                        case "p","adjusted","scaled" -> require(x>=0 && x<=1,"Probability outside [0,1]");
                        case "se","df","dispersion" -> require(x>0,"Invalid "+name);
                        case "sd" -> require(x>=0,"Negative standard deviation");
                    }
                }
                values.add(row.toList());
            }
        }
        require(!values.isEmpty(),"Empty "+path.getFileName());
        return values;
    }

    private static void require(boolean pass,String message) throws IOException {
        if (!pass) throw new IOException(message);
    }

    private static void rows(Path src,String table,String header,int n) throws IOException {
        try (var input=open(src.resolve("selected.tsv"),"id");
             var in=open(src.resolve(table+".tsv"))) {
            var expected=List.of(header.split(" "));
            require(in.getHeaderNames().equals(expected),"Check "+table+" header");
            var original=input.iterator();
            int count=0;
            for (var row:in) {
                require(original.hasNext() && field(row,"id").equals(field(original.next(),"id")),
                        "Result identifiers or order differ from the input");
                for (int j=1;j<expected.size();j++) {
                    String name=expected.get(j);
                    double x=number(field(row,name),name);
                    if (name.equals("scaled")) require(x>=0 && x<=1,"Invalid scaled residual");
                }
                count++;
            }
            require(!original.hasNext() && count==n,"Incomplete "+table+" table");
        }
    }

    private static Set<String> keys(List<List<String>> rows) {
        var keys=new HashSet<String>();
        for (var r:rows) keys.add(r.get(0));
        return keys;
    }

    static void accept(Path src,Path dir,Map<String,Object> cfg,List<String> warnings) throws IOException {
        int n=(int)cfg.get("rows");
        var completion=JsonParser.parseString(Files.readString(src.resolve("done.json"))).getAsJsonObject();
        require(completion.getAsJsonArray("rows").get(0).getAsInt()==n,"Worker row count mismatch");
        for (var note:completion.getAsJsonArray("notes")) warnings.add("R reported "+note.getAsString());
        var tables=new ArrayList<>(List.of("models","coefficients","versions","fitted"));
        var models=read(src.resolve("models.tsv"),"model n parameters loglik aic bic dispersion");
        boolean nested=!((List<?>)cfg.get("test")).isEmpty();
        var labels=nested ? List.of("full","reduced") : List.of("full");
        require(models.size()==labels.size(),"Model count mismatch");
        for (int i=0;i<models.size();i++) {
            var r=models.get(i);
            require(r.get(0).equals(labels.get(i)) && Integer.parseInt(r.get(1))==n,"Mismatched model or sample size");
        }
        var coefs=read(src.resolve("coefficients.tsv"),"model term estimate se z p");
        require(keys(coefs).equals(Set.copyOf(labels)),"Missing model coefficients");
        rows(src,"fitted","id link response",n);
        var pkgs=new HashSet<>(List.of("R","glmmTMB","TMB","jsonlite"));
        var groups=(List<?>)cfg.get("random");
        if (!groups.isEmpty()) {
            var random=read(src.resolve("random.tsv"),"model group levels sd");
            require(random.size()==groups.size()*models.size(),"Missing random effects");
            for (String model:labels) for (Object group:groups)
                require(random.stream().anyMatch(r->r.get(0).equals(model) && r.get(1).equals(group)
                        && Integer.parseInt(r.get(2))>=2),"Missing group or levels");
            tables.add("random");
        }
        if (nested) {
            var r=read(src.resolve("lrt.tsv"),"statistic df p");
            require(r.size()==1,"Expected one likelihood-ratio test");
            validateLrt(models.get(1),models.get(0),r.get(0));
            tables.add("lrt");
        }
        var names=(List<?>)cfg.get("emmeans");
        if (!names.isEmpty()) {
            var means=read(src.resolve("means.tsv"),"factor stratum level estimate se df");
            var pairs=read(src.resolve("pairs.tsv"),"factor stratum contrast estimate se df statistic adjusted");
            require(keys(means).equals(Set.copyOf(names)) && keys(pairs).equals(Set.copyOf(names)),"Missing marginal comparisons");
            var levels=new HashMap<List<String>,Set<String>>();
            for (var row:means) {
                require((boolean)cfg.get("stratify")==!row.get(1).isEmpty(),"Unexpected marginal stratum");
                require(levels.computeIfAbsent(row.subList(0,2),k->new HashSet<>()).add(row.get(2)),"Duplicate mean");
            }
            var counts=new HashMap<List<String>,Integer>();
            for (var row:pairs) counts.merge(row.subList(0,2),1,Integer::sum);
            require(counts.keySet().equals(levels.keySet()),"Missing comparison family");
            for (var entry:levels.entrySet()) {
                long size=entry.getValue().size();
                require(counts.get(entry.getKey())==size*(size-1)/2,"Incomplete pairwise family");
            }
            pkgs.add("emmeans");
            tables.addAll(List.of("means","pairs"));
            if ("none".equals(cfg.get("adjust"))) warnings.add("The comparison p-values are unadjusted.");
        }
        if ((boolean)cfg.get("diagnostics")) {
            rows(src,"residuals","id scaled",n);
            var tests=read(src.resolve("diagnostics.tsv"),"test statistic p");
            require(tests.size()==2 && keys(tests).equals(Set.of("uniformity","dispersion")),"Incomplete residual diagnostics");
            tables.addAll(List.of("residuals","diagnostics"));
            pkgs.add("DHARMa");
        }
        var versions=read(src.resolve("versions.tsv"),"package version");
        require(keys(versions).equals(pkgs),"Missing package versions");
        for (String table:tables) Files.move(src.resolve(table+".tsv"),dir.resolve(table+".tsv"));
    }

    static void validateLrt(List<String> reduced,List<String> full,List<String> result) throws IOException {
        var expected=PairedModelTests.likelihood(Double.parseDouble(reduced.get(3)),Integer.parseInt(reduced.get(2)),
                Double.parseDouble(full.get(3)),Integer.parseInt(full.get(2)));
        double tolerance=1e-10+1e-13*Math.abs(Double.parseDouble(full.get(3)));
        require(Math.abs(expected.statistic()-Double.parseDouble(result.get(0)))<=tolerance
                && expected.df()==Integer.parseInt(result.get(1))
                && Math.abs(expected.p()-Double.parseDouble(result.get(2)))<=tolerance,
                "Nested likelihood-ratio test disagrees with the model log likelihoods");
    }
}
