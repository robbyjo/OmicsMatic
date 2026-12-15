/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class RStatsOriginal {
    private RStatsOriginal() {}
    static final Set<String> OPTIONS = Set.of("input","out","family","response","covariates","factors",
            "reference-levels","intercept","weights","trials","na-action","ci","confidence","alternative",
            "null-odds","workspace","correct","adjust-group","rscript","expected-version","timeout");
    static final String HELP = """
            r-stats regression-original --input DATA.tsv[.gz] --family gaussian|binomial|quasibinomial
              --response COLUMN [--covariates x,y --factors y --reference-levels y=control]
              [--intercept true|false --weights COL --trials TOTAL --na-action fail|omit --ci wald|profile] --out NEW
            r-stats fisher-original --input TABLES.tsv[.gz] --out NEW [--alternative two.sided|less|greater
              --null-odds 1 --confidence .95 --workspace 200000]
            r-stats contingency-original --input TABLES.tsv[.gz] --out NEW [--correct true|false --adjust-group COL]
              Long tables: id,row,column,count, one row per cell. Also accepts compact 2-by-2 id,a,b,c,d.
            r-stats ivw-original --input FOLDS.tsv[.gz] --out NEW (named columns id,fold,beta,se)
              All operations accept --rscript PATH --expected-version VERSION --timeout SECONDS.
            """;

    static List<String> names(String csv) throws IOException {
        if (csv.isEmpty()) return List.of();
        var fields = Arrays.stream(csv.split(",", -1)).map(String::strip).toList();
        if (fields.stream().anyMatch(String::isEmpty) || fields.stream().distinct().count() != fields.size())
            throw new IOException("Supply distinct nonempty comma-separated column names");
        return fields;
    }

    private static String choice(Map<String,String> o, String key, String... allowed) throws IOException {
        String value = o.getOrDefault(key, allowed[0]);
        if (!List.of(allowed).contains(value)) throw new IOException("Choose --" + key + " " + String.join("|", allowed));
        return value;
    }

    static Map<String,Object> request(String operation, Map<String,String> o) throws IOException {
        Set<String> active = switch(operation) {
            case "regression-original" -> Set.of("response","family","covariates","factors","reference-levels","intercept",
                    "weights","trials","na-action","ci","confidence");
            case "fisher-original" -> Set.of("alternative","null-odds","confidence","workspace");
            case "contingency-original" -> Set.of("correct","adjust-group");
            case "ivw-original" -> Set.of();
            default -> throw new IOException("Unknown original R stats operation " + operation);
        };
        for (String opt : o.keySet()) if (!active.contains(opt) && !Set.of("input","out","rscript","expected-version","timeout").contains(opt))
            throw new IOException("--" + opt + " does not apply to " + operation);
        var q = new LinkedHashMap<String,Object>();
        q.put("operation", operation);
        if (o.containsKey("expected-version")) q.put("expected_version", FollowupSupport.required(o,"expected-version"));
        if (active.contains("confidence")) {
            double level = decimal(o,"confidence",0.95);
            if (!(level > 0 && level < 1)) throw new IOException("Confidence must be strictly between 0 and 1");
            q.put("confidence",level);
        }
        if (operation.equals("regression-original")) {
            String response = FollowupSupport.required(o,"response");
            var x = names(o.getOrDefault("covariates",""));
            var factors = names(o.getOrDefault("factors",""));
            if (x.contains(response) || !x.containsAll(factors)) throw new IOException("Response and covariates must be distinct; each factor must be a covariate");
            var refs = new LinkedHashMap<String,String>();
            if (o.containsKey("reference-levels")) for (String term : o.get("reference-levels").split(",",-1)) {
                String[] pair = term.split("=",2);
                if (pair.length != 2 || !factors.contains(pair[0]) || pair[1].isEmpty() || refs.putIfAbsent(pair[0],pair[1])!=null)
                    throw new IOException("Use --reference-levels FACTOR=LEVEL for distinct declared factors");
            }
            q.put("response",response); q.put("covariates",x); q.put("factors",factors); q.put("references",refs);
            q.put("intercept",FollowupSupport.bool(o,"intercept",true));
            if (x.isEmpty() && Boolean.FALSE.equals(q.get("intercept"))) throw new IOException("Supply at least one covariate without an intercept");
            String family = choice(o,"family","gaussian","binomial","quasibinomial");
            q.put("family",family);
            q.put("na_action",choice(o,"na-action","fail","omit")); q.put("ci",choice(o,"ci","wald","profile"));
            if (q.get("ci").equals("profile") && !family.equals("binomial")) throw new IOException("Profile likelihood intervals require binomial family");
            if (o.containsKey("trials") && family.equals("gaussian")) throw new IOException("--trials requires a binomial family");
            if (o.containsKey("trials") && response.equals(o.get("trials"))) throw new IOException("Specify distinct success and total-trials columns");
            for (String key:List.of("trials","weights")) if(o.containsKey(key)) q.put(key,FollowupSupport.required(o,key));
        } else if (operation.equals("fisher-original")) {
            q.put("alternative",choice(o,"alternative","two.sided","less","greater"));
            double odds = decimal(o,"null-odds",1);
            if(odds<0) throw new IOException("Supply nonnegative null odds");
            q.put("odds",odds);q.put("workspace",FollowupSupport.integer(o,"workspace",200000,1,Integer.MAX_VALUE));
        } else if (operation.equals("contingency-original")) {
            q.put("correct",FollowupSupport.bool(o,"correct",true));
            if (o.containsKey("adjust-group")) q.put("adjust_group",FollowupSupport.required(o,"adjust-group"));
        }
        return q;
    }

    private static double decimal(Map<String,String> o,String key,double fallback) throws IOException {
        try {
            double x=Double.parseDouble(o.getOrDefault(key,Double.toString(fallback)));
            if(Double.isFinite(x)) return x;
        } catch(NumberFormatException ignored) {}
        throw new IOException("Supply a finite --"+key);
    }

    static void run(String operation, Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var q = request(operation,opts);
        Path data = Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        var pin = AnalysisFileSupport.Pin.read(data);
        q.put("input",data.toString()); q.put("input_sha256",pin.sha256());
        Path worker=out.resolve("worker.R"), config=out.resolve("request.json"), log=out.resolve("original.log");
        try {
            try(var stream=RStatsOriginal.class.getResourceAsStream("/org/jlinalg/rstats/fit.R")) {
                if (stream==null) throw new IOException("Restore the complete package containing the R stats worker");
                Files.copy(stream,worker);
            }
            Files.writeString(config,new Gson().toJson(q));
            int status=AnalysisFileSupport.process(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),
                    "--vanilla",worker.toAbsolutePath().toString(),config.toAbsolutePath().toString(),out.toAbsolutePath().toString()),
                    log,out,FollowupSupport.integer(opts,"timeout",3600,1,604800));
            if(status==3) throw new VariantScoreAnalysis.Unavailable(AnalysisFileSupport.diagnostic(log));
            if(status!=0) throw new IOException("Original R stats failed. " + AnalysisFileSupport.diagnostic(log));
        } finally {Files.deleteIfExists(config);Files.deleteIfExists(worker);}
        pin.check();
        try(var r=Files.newBufferedReader(out.resolve("runtime.json"))) {
            var info=JsonParser.parseReader(r).getAsJsonObject();
            if (!pin.sha256().equals(info.get("input_sha256").getAsString()) || !operation.equals(info.get("operation").getAsString())
                    || info.get("input_rows").getAsInt()<1) throw new IOException("Inconsistent R stats result provenance");
            String table=switch(operation) {case "regression-original"->"coefficients.tsv";case "ivw-original"->"ivw.tsv";default->"tests.tsv";};
            try (var rows=Files.lines(out.resolve(table))) {if(rows.limit(2).count()!=2) throw new IOException("Original R stats produced an empty " + table);}
            manifest.put("stats_version",info.get("stats_version").getAsString());
            for(var warning:info.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
        }
    }
}
