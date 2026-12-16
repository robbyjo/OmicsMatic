/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs a separately installed OncoKB annotator at an explicitly selected official instance. */
final class OncoKbOriginal {
    static final Set<String> OPTIONS=Set.of("input","out","instance","event-type","annotator","python",
            "token-file","tumor-type","reference-genome","query-type","gain-loss","timeout");
    private static final Set<String> EVENTS=Set.of("mutation","cna","structural","fusion");
    private OncoKbOriginal() {}

    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String instance=FollowupSupport.required(opts,"instance");
        if(!Set.of("licensed","demo").contains(instance)) throw new IOException("Explicitly select --instance demo or licensed");
        String event=opts.getOrDefault("event-type","mutation");
        if(!EVENTS.contains(event)) throw new IOException("Choose --event-type mutation, cna, structural or fusion");
        String query=opts.getOrDefault("query-type","HGVSp_Short");
        if(query.equalsIgnoreCase("HGVSc")) throw new IOException("OncoKB 4.1.0 provides HGVSc annotation only for germline events. Supply somatic HGVSg, Genomic_Change, HGVSp or HGVSp_Short.");
        if(!Set.of("HGVSp_Short","HGVSp","HGVSg","Genomic_Change").contains(query)) throw new IOException("Use HGVSp_Short, HGVSp, HGVSg or Genomic_Change for a somatic query");
        if(!event.equals("mutation") && (opts.containsKey("query-type")||opts.containsKey("reference-genome")))
            throw new IOException("Use --query-type and --reference-genome only for somatic mutations");
        if(opts.containsKey("reference-genome")&&!Set.of("GRCh37","GRCh38").contains(opts.get("reference-genome")))
            throw new IOException("Choose GRCh37 or GRCh38 for --reference-genome");
        if(!event.equals("cna")&&opts.containsKey("gain-loss")) throw new IOException("Use --gain-loss only with --event-type cna");
        boolean gains=FollowupSupport.bool(opts,"gain-loss",false);
        int seconds=FollowupSupport.integer(opts,"timeout",600,1,Integer.MAX_VALUE);
        if(instance.equals("demo")&&opts.containsKey("token-file")) throw new IOException("Select the public demo without supplying a private credential");
        String token=opts.getOrDefault("token-file",System.getenv("ONCOKB_TOKEN_FILE"));
        if(instance.equals("licensed")&&(token==null||token.isBlank()||!Files.isReadable(Path.of(token))||!Files.isRegularFile(Path.of(token))))
            throw new VariantScoreAnalysis.Unavailable("Licensed API access requires your approved private token file. Set --token-file or ONCOKB_TOKEN_FILE. Obtain access for this use at https://www.oncokb.org/dataAccess");
        Path source=Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        if(!Files.isRegularFile(source)||!Files.isReadable(source)) throw new VariantScoreAnalysis.Unavailable("Provide a readable tab-separated event file with --input");
        String annotator=opts.getOrDefault("annotator",System.getenv("ONCOKB_ANNOTATOR"));
        if(annotator==null||annotator.isBlank()) annotator=Path.of(System.getProperty("user.home"),".local","share","omicsmatic","oncokb","4.1.0").toString();
        Path install=Path.of(annotator).toAbsolutePath().normalize();
        if(!Files.exists(install)) throw new VariantScoreAnalysis.Unavailable("Install official oncokb-annotator v4.1.0 and use --annotator to select its release directory or selected script");
        Path worker=out.resolve("oncokb-worker.py"), result=out.resolve("annotated.tsv"), log=out.resolve("runtime.log");
        String initialHash=FollowupSupport.hash(source);
        try (var resource=OncoKbOriginal.class.getResourceAsStream("/org/jlinalg/oncokb/annotate.py")) {
            if(resource==null) throw new IOException("The application is missing its OncoKB worker. Restore the complete JAR");
            Files.copy(resource,worker);
        }
        try {
            String python=opts.getOrDefault("python","python");
            var cmd=new ArrayList<>(List.of(python,"-I","-B",worker.toAbsolutePath().toString(),"--input",source.toString(),
                    "--out",out.toAbsolutePath().toString(),"--annotator",install.toString(),"--instance",instance,
                    "--event-type",event,"--query-type",query,"--gain-loss",Boolean.toString(gains)));
            if(instance.equals("licensed")) {cmd.add("--token-file");cmd.add(Path.of(token).toAbsolutePath().toString());}
            for(String key:List.of("tumor-type","reference-genome")) if(opts.containsKey(key)){cmd.add("--"+key);cmd.add(opts.get(key));}
            var builder=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(log.toFile());
            builder.environment().remove("ONCOKB_API_TOKEN"); builder.environment().remove("ONCOKB_TOKEN");
            Process child;
            try {child=builder.start();}
            catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Provide --python with an installed Python 3, requests and urllib3 for OncoKB Annotator");}
            try {
                if(!child.waitFor(seconds,TimeUnit.SECONDS))throw new IOException("OncoKB exceeded "+seconds+" seconds. Check service availability and raise --timeout if appropriate");
            } finally {
                if(child.isAlive()){OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);child.destroyForcibly();child.waitFor();}
            }
            if(child.exitValue()!=0) {
                String action=Files.size(log)<=4096 ? Files.readString(log,StandardCharsets.UTF_8).strip() : "The configured Python environment failed; verify its dependencies.";
                if(child.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(action);
                throw new IOException(action.isEmpty()?"The original annotator exited without results. Check event columns, dependencies and service availability.":action);
            }
            JsonObject report;
            try(var reader=Files.newBufferedReader(out.resolve("runtime.json"))){report=JsonParser.parseReader(reader).getAsJsonObject();}
            long n=report.get("rows").getAsLong(),annotated=report.get("annotated_rows").getAsLong();
            if(!instance.equals(report.get("instance").getAsString())||!event.equals(report.get("event_type").getAsString())
                ||!"4.1.0".equals(report.get("annotator_version").getAsString())||!initialHash.equals(report.get("input_sha256").getAsString())
                ||!initialHash.equals(FollowupSupport.hash(source))||!FollowupSupport.hash(result).equals(report.get("output_sha256").getAsString())
                ||n<1||annotated<0||annotated>n||report.get("annotation_columns").getAsInt()<1)
                throw new IOException("Original output identity, row counts or source digest disagree. Restore stable inputs and retry");
            if(annotated<n)warnings.add("The original annotated "+annotated+" of "+n+" events. Inspect the ANNOTATED and coverage fields.");
            if(!report.getAsJsonObject("versions").has("dataVersion")) warnings.add("The source did not provide its knowledgebase version.");
            manifest.put("upstream",report);
        } finally {Files.deleteIfExists(worker);}
    }
}
