/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.zip.ZipInputStream;

final class IdepCli {
    static final String HELP = """
            idep counts-original (--request schema2.json | --counts FILE [--design FILE]) --out NEW
              --runtime AUDITED_PROVIDER --transport WEBSOCKET_PROVIDER [--python EXEC]
              Count options: --min-cpm 0.5 --min-samples 1 --pseudocount 4 --fdr 0.10 --min-fold-change 2 --seed 24405
              The full schema-2 request supports factors, contrasts, interactions, blocking, thresholds and ID mapping.
              Windows R 4.6.1 / Shiny 1.14.0 / iDEP 2.4.4 / DESeq2. Original results: session/. Tables: tables/.
              Provider defaults can be supplied through OMICSMATIC_IDEP_RUNTIME, OMICSMATIC_IDEP_TRANSPORT and OMICSMATIC_IDEP_PYTHON.
            """;
    private static final Set<String> OPTIONS=Set.of("request","counts","design","runtime","transport","python","out",
            "min-cpm","min-samples","pseudocount","fdr","min-fold-change","seed");
    private IdepCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);out.print(IdepPreprocess.HELP);return 0;}
        if (args[0].equals("preprocess")) return IdepPreprocess.run(args,out,err);
        if (!args[0].equals("counts-original")) {err.println("FAIL2. Unknown idep operation. See idep --help.");return 2;}
        if (args.length==1 || Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("idep",args[0],o,out,err,(w,m,a)->original(o,w,m,a));
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage());return 2;}
    }
    private static String setting(Map<String,String> options,String key,String fallback) {
        return options.getOrDefault(key,System.getenv().getOrDefault("OMICSMATIC_IDEP_"+key.toUpperCase(Locale.ROOT),fallback));
    }
    private static Path provider(Map<String,String> o,String key) throws IOException {
        String name=setting(o,key,"");
        if (name.isBlank()) throw new VariantScoreAnalysis.Unavailable("Supply --"+key+" for the audited iDEP 2.4.4 Windows Shiny profile");
        Path path=Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path.resolve("READY.json")) || !Files.isRegularFile(path.resolve("COMPLETED.json")))
            throw new VariantScoreAnalysis.Unavailable("Restore the complete --"+key+" provider at "+path);
        return path;
    }
    private static JsonObject json(Path p) throws IOException {
        try (var r=Files.newBufferedReader(p)) {return JsonParser.parseReader(r).getAsJsonObject();}
    }
    private static Path input(String value) throws IOException {
        Path p=Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore supplied input "+p);
        return p;
    }
    static Path request(Map<String,String> o,Path root) throws IOException {
        if (o.containsKey("request")==o.containsKey("counts")) throw new IOException("Choose exactly one of --counts or --request");
        if (o.containsKey("request")) {
            for (String k:List.of("design","min-cpm","min-samples","pseudocount","fdr","min-fold-change","seed"))
                if (o.containsKey(k)) throw new IOException("Set "+k+" inside the supplied --request");
            Path p=input(o.get("request"));
            if (Files.size(p)>1048576) throw new IOException("Supply a schema-2 request within 1 MiB");
            var j=json(p);if (!j.has("schema") || j.get("schema").getAsInt()!=2) throw new IOException("Use the schema-2 iDEP genuine-session request");
            return p;
        }
        JsonObject j;
        try (var r=IdepCli.class.getResourceAsStream("/org/jlinalg/idep/counts-profile.json")) {
            if (r==null) throw new IOException("Rebuild with the iDEP request profile");
            j=JsonParser.parseString(new String(r.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8)).getAsJsonObject();
        }
        j.addProperty("expression",input(o.get("counts")).toString());
        if (o.containsKey("design")) j.addProperty("design",input(o.get("design")).toString());
        var pre=j.getAsJsonObject("preprocess");var a=j.getAsJsonObject("analysis");
        if(o.containsKey("min-cpm"))pre.addProperty("min_counts",Double.parseDouble(o.get("min-cpm")));
        if(o.containsKey("min-samples"))pre.addProperty("n_min_samples_count",Integer.parseInt(o.get("min-samples")));
        if(o.containsKey("pseudocount"))pre.addProperty("counts_log_start",Double.parseDouble(o.get("pseudocount")));
        if(o.containsKey("fdr"))a.addProperty("fdr",Double.parseDouble(o.get("fdr")));
        if(o.containsKey("min-fold-change"))a.addProperty("min_fold_change",Double.parseDouble(o.get("min-fold-change")));
        if(o.containsKey("seed"))j.getAsJsonObject("rng").addProperty("seed",Integer.parseInt(o.get("seed")));
        Path p=root.resolve("request.json");Files.writeString(p,j+"\n");return p;
    }
    private static Path extract(Path work) throws IOException {
        Path engine=Files.createDirectory(work.resolve("launcher"));
        try (var resource=IdepCli.class.getResourceAsStream("/org/jlinalg/idep/idep-session.zip")) {
            if (resource==null) throw new IOException("Rebuild with the project iDEP session engine");
            try (var zip=new ZipInputStream(resource)) {
                for (var entry=zip.getNextEntry();entry!=null;entry=zip.getNextEntry()) {
                    Path file=engine.resolve(entry.getName()).normalize();
                    if (!file.startsWith(engine)) throw new IOException("Invalid packaged engine member");
                    if (!entry.isDirectory()) {Files.createDirectories(file.getParent());Files.copy(zip,file);}
                }
            }
        }
        return engine;
    }
    private static int process(List<String> command,Path log) throws IOException,InterruptedException {
        Process p=new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {return p.waitFor();}
        finally {if(p.isAlive()) {p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();}}
    }
    private static void original(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path root=work.getParent(),req=request(o,root);
        if (!System.getProperty("os.name","").toLowerCase(Locale.ROOT).contains("windows"))
            throw new VariantScoreAnalysis.Unavailable("Use audited Windows R 4.6.1 and Shiny for counts-original; idep preprocess reads count matrices on this operating system");
        Path runtime=provider(o,"runtime"),transport=provider(o,"transport");
        String python=setting(o,"python","python");
        var info=json(runtime.resolve("READY.json"));
        if (!info.has("rscript")) throw new IOException("Invalid audited provider READY.json");
        Path engine=extract(work),session=root.resolve("session");
        int exit;
        try {exit=process(List.of(python,"-X","utf8","-B",engine.resolve("run.py").toString(),"--runtime",runtime.toString(),
                   "--transport",transport.toString(),"--request",req.toString(),"--out",session.toString()),root.resolve("upstream.log"));}
        catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("Cannot start the verified Python interpreter. Supply --python");}
        manifest.put("iDEP_version","2.4.4");manifest.put("request_sha256",FollowupSupport.hash(req));
        if (exit!=0) {
            Path f=session.resolve("FAILURE.json");String reason=Files.isRegularFile(f)?json(f).get("cause").getAsString():"Inspect upstream.log";
            if(exit==3)throw new VariantScoreAnalysis.Unavailable(reason+". Restore the audited provider and matching Python interpreter");
            throw new IOException("Original Shiny session failed: "+reason+". See session/FAILURE.json, session/WARNINGS.md and upstream.log");
        }
        var result=json(session.resolve("COMPLETED.json"));
        if(!result.get("analysis_admitted").getAsBoolean() || !json(session.resolve("RUN.json")).get("genuine_shiny_session_recorded").getAsBoolean())
            throw new IOException("Incomplete genuine iDEP Shiny session");
        Path rds=session.resolve("original/complete-original-returns.rds");
        manifest.put("complete_original_return_sha256",FollowupSupport.hash(rds));
        var status=json(session.resolve("original/R-status.json"));
        if(status.has("adapter_warnings"))for(var e:status.getAsJsonArray("adapter_warnings"))warnings.add(e.getAsString());
        if(result.get("original_condition_count").getAsInt()>0)warnings.add("Original R messages and conditions are recorded in session/WARNINGS.md and session/original/complete-conditions.rds.");
        Path exporter=work.resolve("export.R");
        try (var src=IdepCli.class.getResourceAsStream("/org/jlinalg/idep/export.R")) {
            if(src==null)throw new IOException("Missing project exporter. The genuine original return is in session/original");
            Files.copy(src,exporter);
        }
        int code=process(List.of(info.get("rscript").getAsString(),"--vanilla",exporter.toString(),rds.toString(),root.resolve("tables").toString()),root.resolve("export.log"));
        if(code!=0)warnings.add("Original RDS preserved. Tabular export exited "+code+". Inspect export.log and rerun export.R with session/original/complete-original-returns.rds.");
        manifest.put("table_export_exit",code);
        Files.delete(exporter);FollowupSupport.removeTree(engine);
    }
}
