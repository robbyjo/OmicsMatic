/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;

final class QvalueOriginal {
    private QvalueOriginal() {}
    private static final Set<String> COMMON=Set.of("input","out","id-column","rscript","expected-version","timeout");
    private static final Set<String> ESTIMATOR=Set.of("lambda","pi0-method","smooth-df","smooth-log");
    private static final Set<String> DENSITY=Set.of("transf","adj","eps","trunc","monotone");
    static final Set<String> OPTIONS=Set.of("input","out","id-column","rscript","expected-version","timeout",
            "p-column","lambda","pi0-method","smooth-df","smooth-log","transf","adj","eps","trunc","monotone",
            "pi0","fdr-level","pfdr","lfdr-out","stat-column","null","pool");
    static final String HELP="""
            qvalue estimate-original|pi0-original|lfdr-original|truncp-original --input TESTS.tsv[.gz] --out NEW
              [--p-column p --id-column ID --lambda .05,.3,.6,.9 --pi0-method smoother|bootstrap --smooth-df 3 --smooth-log false]
              Estimate and truncated: --pi0 P --pfdr true|false --fdr-level FDR --lfdr-out true|false
              Local FDR: --transf probit|logit --adj 1.5 --eps 1e-8 --trunc true|false --monotone true|false
              Truncated P values require a qvalue installation exporting qvalue_truncp.
            qvalue empirical-original --input OBS.tsv[.gz] --null NULL.tsv[.gz] --out NEW [--stat-column stat --id-column ID --pool true|false]
              Null TSV has numeric data columns with headers; rows follow original matrix order.
              All original operations accept --rscript PATH --expected-version VERSION --timeout SECONDS.
            """;

    static Map<String,Object> request(String operation,Map<String,String> opts) throws IOException {
        String op=operation.endsWith("-original") ? operation.substring(0,operation.length()-9) : operation;
        var allowed=new HashSet<>(COMMON);
        switch(op) {
            case "empirical" -> allowed.addAll(Set.of("null","pool","stat-column"));
            case "pi0","estimate","truncp","lfdr" -> {
                allowed.add("p-column");allowed.addAll(ESTIMATOR);
                if(!op.equals("pi0")) {allowed.add("pi0");allowed.addAll(DENSITY);}
                if(op.equals("estimate") || op.equals("truncp")) allowed.addAll(Set.of("pfdr","lfdr-out","fdr-level"));
            }
            default -> throw new IOException("Unknown original qvalue operation "+op);
        }
        var q=new LinkedHashMap<String,Object>();q.put("operation",op);
        for(var entry:opts.entrySet()) {
            String key=entry.getKey(), value=entry.getValue();
            if(!allowed.contains(key)) throw new IOException("--"+key+" is unsupported for "+operation);
            switch(key) {
                case "input","out","rscript","timeout","null" -> { }
                case "expected-version" -> {
                    if(!value.matches("[0-9]+(?:[.-][0-9]+)+")) throw new IOException("Provide a numeric --expected-version");
                    q.put(key,value);
                }
                case "id-column","p-column","stat-column" -> {
                    if(value.isBlank() || value.chars().anyMatch(Character::isISOControl)) throw new IOException("Provide a literal column name for --"+key);
                    q.put(key,value);
                }
                case "pi0-method","transf" -> {
                    var choices=key.equals("transf") ? List.of("probit","logit") : List.of("smoother","bootstrap");
                    if(!choices.contains(value)) throw new IOException("--"+key+" must be "+String.join(" or ",choices));
                    q.put(key,value);
                }
                case "smooth-log","trunc","monotone","pfdr","lfdr-out","pool" -> q.put(key,FollowupSupport.bool(opts,key,false));
                case "lambda" -> {
                    var grid=new ArrayList<Double>();
                    for(String raw:value.split(",",-1)) {
                        double l=PhmTables.number(raw.strip(),"lambda");
                        if(l<0 || l>=1) throw new IOException("Lambda must be in [0,1)");
                        grid.add(l);
                    }
                    if(grid.size()>1 && grid.size()<4) throw new IOException("Supply one lambda or a grid of at least four values");
                    q.put(key,grid);
                }
                default -> {
                    double number=FollowupSupport.number(opts,key,0);
                    if(number<=0 || (Set.of("pi0","fdr-level").contains(key) && number>1) || (key.equals("eps") && number>=.5))
                        throw new IOException("Invalid --"+key+"; use a positive value in the documented range");
                    q.put(key,number);
                }
            }
        }
        if(op.equals("empirical")) FollowupSupport.required(opts,"null");
        if(opts.containsKey("pi0") && opts.keySet().stream().anyMatch(ESTIMATOR::contains))
            throw new IOException("Choose an estimated pi0 with lambda settings or a fixed --pi0");
        if(Boolean.FALSE.equals(q.get("lfdr-out")) && opts.keySet().stream().anyMatch(DENSITY::contains))
            throw new IOException("Enable --lfdr-out to set local FDR options");
        return q;
    }

    static void run(String operation,Map<String,String> opts,Path out,Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var q=request(operation,opts);String op=q.get("operation").toString();
        Path input=Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        var inputPin=Impute5Original.Pin.read(input);q.put("input",input.toString());q.put("input_sha256",inputPin.sha256());
        Impute5Original.Pin nullPin=null;
        if(op.equals("empirical")) {
            Path nullFile=Path.of(opts.get("null")).toAbsolutePath().normalize();
            nullPin=Impute5Original.Pin.read(nullFile);q.put("null_file",nullFile.toString());q.put("null_sha256",nullPin.sha256());
        }
        int timeout=FollowupSupport.integer(opts,"timeout",3600,1,604800);
        String r=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
        Path worker=out.resolve("original.R"),job=out.resolve("request.json"),log=out.resolve("original.log");
        try {
            try(var source=QvalueOriginal.class.getResourceAsStream("/org/jlinalg/qvalue/fit.R")) {
                if(source==null) throw new IOException("Restore the complete JAR containing the original qvalue worker");
                Files.copy(source,worker);
            }
            Files.writeString(job,new Gson().toJson(q));
            int rc=Impute5Original.process(List.of(r,"--vanilla",worker.toAbsolutePath().toString(),
                    job.toAbsolutePath().toString(),out.toAbsolutePath().toString()),log,out,timeout);
            if(rc==3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if(rc!=0) throw new IOException("Original "+op+" failed. "+Impute5Original.diagnostic(log));
            inputPin.check();if(nullPin!=null) nullPin.check();
            try(var reader=Files.newBufferedReader(out.resolve("runtime.json"))) {
                var info=JsonParser.parseReader(reader).getAsJsonObject();
                if(!info.get("operation").getAsString().equals(op) || !info.get("input_sha256").getAsString().equals(inputPin.sha256())
                        || (nullPin!=null && !info.get("null_sha256").getAsString().equals(nullPin.sha256())))
                    throw new IOException("Original result identifies a different operation or input");
                int n=info.get("rows").getAsInt(),used=info.get("n_used").getAsInt();
                if(n<1 || used<1 || used>n) throw new IOException("Invalid qvalue input counts");
                if(op.equals("empirical")) verify(out,"empirical.tsv",List.of("row","id","stat","p"),n);
                else {
                    verify(out,"pi0.tsv",List.of("pi0","pi1","n"),1);
                    verify(out,"lambda.tsv",List.of("lambda","pi0_lambda","pi0_smooth"),info.get("lambda_rows").getAsInt());
                    if(!op.equals("pi0")) verify(out,"rows.tsv",List.of("row","id","p","qvalue","lfdr","significant"),n);
                }
                for(String key:List.of("qvalue_version","r_version","operation")) manifest.put("original_"+key,info.get(key).getAsString());
                manifest.put("rows",n);manifest.put("nonmissing",used);
                for(var warning:info.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
            }
        } finally {Files.deleteIfExists(job);Files.deleteIfExists(worker);}
    }

    private static void verify(Path out,String name,List<String> header,int expected) throws IOException {
        try(var reader=Files.newBufferedReader(out.resolve(name));
            var csv=CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get().parse(reader)) {
            var rows=csv.iterator();
            if(!rows.hasNext() || !rows.next().toList().equals(header)) throw new IOException("Unexpected header in "+name);
            int count=0;
            while(rows.hasNext()) {
                var row=rows.next();count++;
                if(row.size()!=header.size() || (header.get(0).equals("row") && !row.get(0).equals(Integer.toString(count))))
                    throw new IOException("Malformed result in "+name+" at row "+count);
            }
            if(count!=expected) throw new IOException("Unexpected row count in "+name);
        }
    }
}
