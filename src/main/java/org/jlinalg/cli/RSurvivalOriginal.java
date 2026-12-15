/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;

final class RSurvivalOriginal {
    private RSurvivalOriginal() {}
    static final Set<String> OPTIONS = Set.of("out","input","time","event","id","start","weights","group","strata",
            "covariates","factors","reference-levels","interactions","time-interactions","time-transform",
            "ties","rho","confidence","conf-type","na-action","rscript","expected-version","timeout",
            "engine","scale","survminer-version","ggsurvfit-version","risk-table","censor","show-ci",
            "ph-test","contrasts","multcomp-version");
    static final String HELP = """
            r-survival coxph-original --input DATA.tsv[.gz] --time COL --event COL --covariates x,y --out NEW
              [--factors y --reference-levels y=WT --ties efron|breslow|exact --strata COL,... --start COL --id COL
               --weights COL --confidence .95 --interactions x:y --time-interactions x --time-transform identity|log]
              [--ph-test true] [--contrasts FILE.tsv[.gz] --multcomp-version 1.4-26]
            The PH test uses cox.zph with its default KM transform, term tests and GLOBAL test.
            Contrasts have columns contrast, term, weight. Each named group is one original multcomp::glht test.
            r-survival survfit-original --input DATA.tsv[.gz] --time COL --event COL --out NEW [--group COL,...]
              [--start COL --id COL --weights COL --confidence .95 --conf-type log|log-log|plain|logit|arcsin|none]
            r-survival survdiff-original --input DATA.tsv[.gz] --time COL --event COL --group COL,... --out NEW
              [--strata COL,... --rho 0]
            r-survival km-plot-original --input DATA.tsv[.gz] --time COL --event COL --out NEW [--group COL,...]
              [--engine survminer|ggsurvfit --scale survival|risk --survminer-version 0.4.9 --ggsurvfit-version 1.0.0
               --risk-table true|false --censor true|false --show-ci true|false]
            All original operations accept --na-action omit|fail, --rscript PATH, --expected-version VERSION and --timeout SECONDS.
            Events use 1 for an event and 0 for censoring. Cox categorical effects require --factors.
            Reference levels containing a comma can be supplied as a JSON object using --reference-levels.
            """;
    private static final Set<String> COMMON=Set.of("out","input","time","event","na-action","rscript","expected-version","timeout");
    private static final Map<String,Set<String>> SPECIFIC = Map.of(
            "coxph", Set.of("covariates","factors","reference-levels","strata","ties","start","id","weights","confidence",
                    "interactions","time-interactions","time-transform","ph-test","contrasts","multcomp-version"),
            "survfit", Set.of("group","start","id","weights","confidence","conf-type"),
            "km-plot", Set.of("group","confidence","conf-type","engine","scale","survminer-version","ggsurvfit-version","risk-table","censor","show-ci"),
            "survdiff", Set.of("group","strata","rho"));
    static Map<String,Object> request(String op,Map<String,String> opts) throws IOException {
        if(!SPECIFIC.containsKey(op)) throw new IOException("Unknown R survival operation "+op);
        for(String k:opts.keySet()) if(!COMMON.contains(k)&&!SPECIFIC.get(op).contains(k))
            throw new IOException("--"+k+" is not supported by "+op);
        var q=new LinkedHashMap<String,Object>();q.put("operation",op);
        for(String k:List.of("time","event")) q.put(k,column(FollowupSupport.required(opts,k)));
        if(q.get("time").equals(q.get("event"))) throw new IOException("Time and event must be separate fields");
        q.put("na_action",choice(opts,"na-action","omit","omit","fail"));
        if(opts.containsKey("expected-version")) q.put("expected_version",version(opts.get("expected-version")));
        for(String k:List.of("start","id","weights")) if(opts.containsKey(k)) q.put(k,column(opts.get(k)));
        for(String k:List.of("strata","group")) if(opts.containsKey(k)) q.put(k,columns(opts.get(k)));
        if(!op.equals("survdiff")) {
            double conf=FollowupSupport.number(opts,"confidence",.95);
            if(conf<=0 || conf>=1) throw new IOException("Confidence must be strictly between 0 and 1");
            q.put("confidence",conf);
        }
        if(op.equals("coxph")) {
            List<String> predictors=columns(FollowupSupport.required(opts,"covariates"));
            List<String> factors=opts.containsKey("factors")?columns(opts.get("factors")):List.of();
            if(!predictors.containsAll(factors)) throw new IOException("Every --factors field must be in --covariates");
            q.put("covariates",predictors);q.put("factors",factors);
            q.put("ties",choice(opts,"ties","efron","efron","breslow","exact"));
            boolean phTest=Boolean.parseBoolean(choice(opts,"ph-test","false","true","false"));
            if(phTest && opts.containsKey("time-interactions"))
                throw new IOException("cox.zph is undefined for tt() models. Test a proportional hazards fit or omit --ph-test");
            q.put("ph_test",phTest);
            if(opts.containsKey("contrasts"))
                q.put("multcomp_version",version(opts.getOrDefault("multcomp-version","1.4-26")));
            else if(opts.containsKey("multcomp-version"))
                throw new IOException("Use --multcomp-version with --contrasts");
            var refs=new LinkedHashMap<String,String>();
            String reference=opts.getOrDefault("reference-levels","");
            if(reference.stripLeading().startsWith("{")) {
                try {
                    var object=JsonParser.parseString(reference).getAsJsonObject();
                    for(var entry:object.entrySet()) {
                        var v=entry.getValue();
                        if(!factors.contains(entry.getKey()) || !v.isJsonPrimitive() || !v.getAsJsonPrimitive().isString()
                                || v.getAsString().isEmpty()) throw new IOException("Supply a string reference level for each named factor");
                        refs.put(entry.getKey(),v.getAsString());
                    }
                } catch(RuntimeException bad) {throw new IOException("Invalid JSON factor reference map",bad);}
            } else if(opts.containsKey("reference-levels")) for(String item:reference.split(",",-1)) {
                String[] p=item.split("=",2);
                if(p.length!=2 || !factors.contains(p[0]) || p[1].isEmpty() || refs.putIfAbsent(p[0],p[1])!=null)
                    throw new IOException("Specify distinct --reference-levels entries as factor=level for fields in --factors");
            }
            q.put("reference_levels",refs);
            if(opts.containsKey("interactions")) {
                var pairs=new ArrayList<List<String>>();var seen=new HashSet<Set<String>>();
                for(String term:opts.get("interactions").split(",",-1)) {
                    String[] p=term.split(":",-1);
                    if(p.length!=2 || p[0].equals(p[1]) || !predictors.containsAll(Arrays.asList(p)) || !seen.add(Set.of(p)))
                        throw new IOException("Use distinct predictor pairs from --covariates, for example --interactions gene:exposure");
                    pairs.add(List.of(p));
                }
                q.put("interactions",pairs);
            }
            if(opts.containsKey("time-interactions")) {
                List<String> time=columns(opts.get("time-interactions"));
                if(!predictors.containsAll(time) || time.stream().anyMatch(factors::contains))
                    throw new IOException("Time-varying effects require numeric covariates. Encode categorical contrasts explicitly");
                q.put("time_interactions",time);
                q.put("time_transform",choice(opts,"time-transform","identity","identity","log"));
            } else if(opts.containsKey("time-transform")) throw new IOException("Provide --time-interactions with --time-transform");
        } else if(!op.equals("survdiff")) {
            q.put("conf_type",choice(opts,"conf-type","log","log","log-log","logit","plain","arcsin","none"));
            if(op.equals("km-plot")) {
                String engine=choice(opts,"engine","survminer","survminer","ggsurvfit");
                q.put("engine",engine);
                q.put("scale",choice(opts,"scale","survival","survival","risk"));
                String other=engine.equals("survminer")?"ggsurvfit":"survminer";
                if(opts.containsKey(other+"-version")) throw new IOException("The requested version must match the selected plotting engine");
                q.put("engine_version",version(opts.getOrDefault(engine+"-version",engine.equals("survminer")?"0.4.9":"1.0.0")));
                for(String k:List.of("risk-table","censor","show-ci")) q.put(k.replace('-','_'), FollowupSupport.bool(opts,k,k.equals("censor")));
                if(Boolean.TRUE.equals(q.get("show_ci"))&&"none".equals(q.get("conf_type"))) throw new IOException("Choose a confidence method when displaying intervals");
            }
        } else {
            if(!opts.containsKey("group")) throw new IOException("Provide --group for the log-rank comparison");
            q.put("rho",FollowupSupport.number(opts,"rho",0));
        }
        return q;
    }
    private static String version(String ver) throws IOException {
        if(!ver.matches("[0-9]+(?:[.-][0-9]+)+")) throw new IOException("Use a numeric R package version, for example 3.7-0");
        return ver;
    }
    private static List<String> columns(String value) throws IOException {
        var result=new ArrayList<String>();var seen=new HashSet<String>();
        for(String raw:value.split(",",-1)) {
            String s=column(raw.strip()); if(!seen.add(s)) throw new IOException("Duplicate field "+s); result.add(s);
        }
        return result;
    }
    private static String column(String s) throws IOException {
        if(s==null || s.isBlank() || s.equals(".") || s.equals("...") || s.matches("\\.\\.[0-9]+") || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Select a distinct, nonempty literal column name");
        return s;
    }
    private static String choice(Map<String,String> opts,String k,String def,String... allowed) throws IOException {
        String val=opts.getOrDefault(k,def);
        if(!List.of(allowed).contains(val)) throw new IOException("Allowed --"+k+" values: "+String.join(", ",allowed));
        return val;
    }
    static void run(String operation, Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String op=operation.endsWith("-original") ? operation.substring(0,operation.length()-9) : operation;
        Map<String,Object> req=request(op,opts);
        Path input=Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        var pin=AnalysisFileSupport.Pin.read(input);
        req.put("input",input.toString());req.put("input_sha256",pin.sha256());
        AnalysisFileSupport.Pin contrastPin=null;
        int contrastCount=0;
        if(opts.containsKey("contrasts")) {
            contrastPin=AnalysisFileSupport.input(opts,"contrasts");
            var contrasts=RSurvivalContrasts.read(contrastPin.path());
            req.put("contrasts",contrasts);
            req.put("contrasts_sha256",contrastPin.sha256());
            contrastCount=contrasts.size();
        }
        Path worker=out.resolve("original.R"),config=out.resolve("request.json");
        int timeout=FollowupSupport.integer(opts,"timeout",3600,1,604800);
        String runner=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
        try {
            try(var stream=RSurvivalOriginal.class.getResourceAsStream("/org/jlinalg/rsurvival/fit.R")) {
                if(stream==null) throw new IOException("Restore the complete package containing the R survival worker");
                Files.copy(stream,worker);
            }
            Files.writeString(config,new Gson().toJson(req));
            Path log=out.resolve("original.log");
            int rc=AnalysisFileSupport.process(List.of(runner,"--vanilla",worker.toAbsolutePath().toString(),
                    config.toAbsolutePath().toString(),out.toAbsolutePath().toString()),log,out,timeout);
            if(rc==3) throw new VariantScoreAnalysis.Unavailable(AnalysisFileSupport.diagnostic(log));
            if(rc!=0) throw new IOException("R survival "+op+" exited "+rc+". "+AnalysisFileSupport.diagnostic(log));
            pin.check();
            if(contrastPin!=null) contrastPin.check();
            try(var reader=Files.newBufferedReader(out.resolve("runtime.json"))) {
                var info=JsonParser.parseReader(reader).getAsJsonObject();
                if(!op.equals(info.get("operation").getAsString()) || !pin.sha256().equals(info.get("input_sha256").getAsString()))
                    throw new IOException("Original result does not identify the requested input and operation");
                int n=info.get("n_used").getAsInt(),omitted=info.get("n_omitted").getAsInt();
                if(n<1 || omitted<0 || n+omitted!=info.get("n_input").getAsInt()) throw new IOException("Invalid original sample counts");
                var declared=info.getAsJsonObject("output_rows");
                Set<String> required=switch(op) {
                    case "coxph" -> Set.of("coefficients.tsv","variance.tsv",
                            opts.containsKey("time-interactions")?"expanded-predictors.tsv":"fitted.tsv");
                    case "survfit" -> Set.of("curve.tsv","medians.tsv");
                    case "km-plot" -> Set.of("curve.tsv","medians.tsv","plot-data.tsv","risk-table.tsv");
                    default -> Set.of("test.tsv","groups.tsv","strata.tsv","variance.tsv");
                };
                if(!declared.keySet().containsAll(required)) throw new IOException("Incomplete original "+op+" result");
                if(Boolean.TRUE.equals(req.get("ph_test"))) {
                    if(!declared.has("ph-test.tsv") || !declared.has("ph-residuals.tsv")
                            || !"km".equals(info.get("ph_transform").getAsString()) || !info.get("ph_terms").getAsBoolean()
                            || info.get("ph_singledf").getAsBoolean() || !info.get("ph_global").getAsBoolean())
                        throw new IOException("Incomplete default term-wise/global cox.zph result");
                    manifest.put("original_ph_transform","km");
                }
                if(contrastPin!=null) {
                    if(!declared.has("contrasts.tsv") || declared.get("contrasts.tsv").getAsInt()!=contrastCount
                            || !contrastPin.sha256().equals(info.get("contrasts_sha256").getAsString()))
                        throw new IOException("Original contrasts do not match the requested file and hypothesis count");
                    manifest.put("contrasts_sha256",contrastPin.sha256());
                    manifest.put("contrast_count",contrastCount);
                    manifest.put("multcomp_version",info.get("multcomp_version").getAsString());
                    manifest.put("contrast_inference",info.get("contrast_method").getAsString());
                }
                for(var e:declared.entrySet()) check(out,e.getKey(),e.getValue().getAsInt());
                for(String field:List.of("survival_version","operation","formula")) manifest.put("original_"+field,info.get(field).getAsString());
                manifest.put("n_used",n);manifest.put("n_omitted",omitted);manifest.put("events",info.get("events").getAsInt());
                for(var w:info.getAsJsonArray("warnings")) warnings.add(w.getAsString());
                if(op.equals("km-plot")) {
                    manifest.put("plot_engine",info.get("engine").getAsString());
                    manifest.put("plot_engine_version",info.get("engine_version").getAsString());
                    try(var pdf=Files.newInputStream(out.resolve("survival.pdf"))) {
                        if(!Arrays.equals(pdf.readNBytes(5),"%PDF-".getBytes(java.nio.charset.StandardCharsets.US_ASCII)))
                            throw new IOException("Invalid original survival PDF");
                    }
                }
            }
        } finally { Files.deleteIfExists(config);Files.deleteIfExists(worker); }
    }
    private static final Map<String,List<String>> HEADERS = Map.ofEntries(
            Map.entry("coefficients.tsv", List.of("term","estimate","hazard_ratio","std_error","statistic","p_value","lower","upper")),
            Map.entry("contrasts.tsv",List.of("contrast","estimate","hazard_ratio","std_error","statistic","p_value","lower","upper")),
            Map.entry("ph-test.tsv",List.of("term","chisq","df","p_value")),
            Map.entry("ph-residuals.tsv",List.of("event_index","time","transformed_time","stratum","term","scaled_schoenfeld")),
            Map.entry("variance.tsv", List.of("row","column","covariance")),Map.entry("fitted.tsv", List.of("input_row","linear_predictor")),
            Map.entry("expanded-predictors.tsv", List.of("expanded_row","linear_predictor")),
            Map.entry("model-tests.tsv", List.of("test","statistic","df","p_value")),
            Map.entry("curve.tsv", List.of("stratum","time","n_risk","n_event","n_censor","survival","std_error","lower","upper")),
            Map.entry("medians.tsv", List.of("stratum","n","events","median","lower","upper")),
            Map.entry("test.tsv", List.of("chisq","df","p_value")),Map.entry("groups.tsv", List.of("group","n","observed","expected")),
            Map.entry("strata.tsv", List.of("group","stratum","observed","expected")),
            Map.entry("plot-data.tsv", List.of("stratum","time","n_risk","n_event","n_censor","estimate")),
            Map.entry("risk-table.tsv", List.of("stratum","time","n_risk")));
    private static void check(Path out,String name,int expected) throws IOException {
        List<String> header=HEADERS.get(name);
        if(header==null || expected<1) throw new IOException("Unexpected R survival result "+name);
        Path p=out.resolve(name);
        if(!Files.isRegularFile(p)) throw new IOException("Missing R survival result "+name);
        try(var reader=Files.newBufferedReader(p);var csv=CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get().parse(reader)) {
            var iter=csv.iterator();
            if(!iter.hasNext() || !iter.next().toList().equals(header)) throw new IOException("Unexpected columns in "+name);
            int n=0;while(iter.hasNext()) { if(iter.next().size()!=header.size()) throw new IOException("Malformed row in "+name); n++; }
            if(n!=expected) throw new IOException("Unexpected number of rows in "+name);
        }
    }
}
