/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.workflow.NfcoreInputBindings;
import static org.jlinalg.cli.NextflowFiles.*;

/** Maintained private-provider original capture execution and portable complete-output audit. */
public final class NfcoreEagerCaptureControlCli {
    private NfcoreEagerCaptureControlCli(){ }
    static final String ACTION="DEVELOPMENT CONTROL: new-controller positive Linux execution is not yet qualified; zero new tool credit. Read WARNINGS.md, FAILURE.json, engine-process/process.stderr and the complete original task trace. Missing/forbidden runtime, image, input, capability or unsupported profile: SKIP3/exit3; skip dependent assessment, provide the exact permitted prerequisite through separate setup and use a NEW output. Invalid data, integrity, process, capacity or interruption: FAIL2/exit2; no completed control, diagnose first. No download, installation, WSL enablement, ID repair, row filtering or likelihood-model substitution occurs during analysis. Keep GATK programs/images and this complete private engine object tree out of GitHub/public artifacts. Academic noncommercial terms, no redistribution and default usage reporting must be explicitly accepted. Successful CONTROL_COMPLETED.json covers the original selected execution and complete VCF/reference/bcftools data contracts only; it does not admit a full EAGER family, author Conda environment, likelihood equivalence or biological result. No-calls stay missing; AD=0 with DP>0 stays literal. Graphviz/optional DAG absence and all original diagnostics remain visible. Saved verification rereads the private captured data; it does not execute programs or readmit the runtime. Hashes establish integrity, not authenticity. Cell Ranger remains excluded; MaxQuant stays skipped/pending.";
    record Request(Path recipe,Path images,Path provider,Path containerHome,Path home,Path setup,int cpus,long memory,boolean accepted,NfcoreEagerCaptureProfile.Limits limits) { }
    static Request request(Path file)throws IOException {
        var d=object(json(file,4_194_304));keys(d,"schema_version","engine_recipe","image_set","private_provider","container_home","nextflow_home","setup_report","executor_cpus","executor_memory_bytes","accepted_academic_noncommercial_terms","audit_limits");integer(d.get("schema_version"),1,1);
        if(!(d.get("accepted_academic_noncommercial_terms") instanceof Boolean accepted))throw new IOException("Explicit academic noncommercial terms boolean required");
        return new Request(path(d.get("engine_recipe")),path(d.get("image_set")),path(d.get("private_provider")),path(d.get("container_home")),path(d.get("nextflow_home")),path(d.get("setup_report")),(int)integer(d.get("executor_cpus"),1,1024),integer(d.get("executor_memory_bytes"),16_777_216,1_099_511_627_776L),accepted,NfcoreEagerCaptureProfile.limits(d.get("audit_limits")));
    }
    private static Path path(Object v)throws IOException {Path p=Path.of(text(v));if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Explicit normalized absolute runtime/declaration paths required");return p;}
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;boolean created=false;
        try {
            if(args.length==1&&args[0].equals("--help")){emit(out,"java -cp omicsmatic.jar org.jlinalg.cli.NfcoreEagerCaptureControlCli --request CAPTURE_REQUEST.json --out NEW_PRIVATE_LINUX_DIRECTORY\njava -cp omicsmatic.jar org.jlinalg.cli.NfcoreEagerCaptureControlCli --verify SAVED_PRIVATE_CONTROL\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")){verify(Path.of(args[1]));emit(out,"Private capture selected source-output contracts verified.\n"+ACTION);return 0;}
            if(args.length!=4||!args[0].equals("--request")||!args[2].equals("--out"))throw new IOException("Require --request FILE --out NEW_PRIVATE_DIRECTORY or --verify SAVED_PRIVATE_CONTROL");
            Path supplied=Path.of(args[1]).toAbsolutePath().normalize();owned=Path.of(args[3]).toAbsolutePath().normalize();directory(owned.getParent());Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# Private capture development control\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);copy(supplied,owned.resolve("request.json"),4_194_304);var r=request(owned.resolve("request.json"));
            if(!r.accepted())throw new NextflowProcess.Unavailable("GATK3.8 terms were not explicitly accepted; licensed capture skipped");
            if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Selected original capture execution requires permitted native x86_64 Linux; keep local WSL disabled");
            for(Path p:List.of(r.containerHome(),r.home(),r.setup()))if(owned.startsWith(p)||p.startsWith(owned))throw new IOException("Private capture output and declared runtimes/setup must be disjoint");
            copy(r.recipe(),owned.resolve("engine-recipe.json"),4_194_304);copy(r.images(),owned.resolve("image-set.json"),1_048_576);copy(r.provider(),owned.resolve("private-provider.json"),1_048_576);
            NfcoreEagerCaptureProfile.provider(object(json(owned.resolve("private-provider.json"),1_048_576)),r.accepted());var recipe=NextflowRecipe.read(owned.resolve("engine-recipe.json"));validateRecipe(recipe,r);
            var material=recipe.sources().get("bundle");var program=recipe.sources().get("gatk3_jar");var bin=recipe.sources().get("gatk3_bin");
            var layout=NfcoreInputBindings.plan(owned.resolve("engine").toString(),material.toString());
            if(!Files.isRegularFile(program))throw new NextflowProcess.Unavailable("Required permitted private GATK3.8 program is missing: "+program);
            if(!pin(program,1_000_000_000,()->{}).equals(NfcoreEagerCaptureProfile.PROGRAM))throw new IOException("Exact private GATK3.8 program bytes differ");
            if(!Files.isDirectory(bin))throw new NextflowProcess.Unavailable("Required exact private gatk3 launcher directory is missing: "+bin);
            try(var entries=Files.list(bin)){if(!entries.map(p->p.getFileName().toString()).collect(java.util.stream.Collectors.toSet()).equals(Set.of("gatk3")))throw new IOException("No additional tool substitutions allowed in private provider directory");}
            Path launcher=bin.resolve("gatk3");if(!Files.isExecutable(launcher))throw new NextflowProcess.Unavailable("Required private gatk3 launcher is missing or forbidden");
            if(!utf8(bytes(launcher,1_048_576)).equals(NfcoreEagerCaptureProfile.launcher(layout.captured(material.relativize(program).toString()))))throw new IOException("Private Java8 gatk3 launcher differs; no provider substitution");
            var containers=new NfcoreEagerContainers("2.4.4",r.containerHome(),owned.resolve("image-set.json"),Files.createDirectory(owned.resolve("container-admission")),recipe.process());
            String overlay=NfcoreEagerCaptureProfile.overlay(containers.overlay(owned.resolve("engine"),r.cpus(),r.memory()),layout,layout.captured(material.relativize(bin).toString()));
            NfcoreEagerSourceCli.validateSource(recipe,overlay,r.containerHome(),r.cpus());var managed=NextflowRuntime.open(r.home(),recipe.profile(),r.setup(),()->{});containers.health();
            Path producing=Path.of(NfcoreEagerCaptureControlCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();
            if(!Files.isRegularFile(producing)||!producing.toString().endsWith(".jar"))throw new NextflowProcess.Unavailable("Use the packaged producing JAR for original capture execution");
            copy(producing,owned.resolve("adapter.jar"),1_000_000_000);writeJson(owned.resolve("context.json"),context(owned));Path root=owned;
            NextflowProcess.Check guard=()->{containers.verify();managed.verify(()->{});if(!NextflowJson.json(context(root)).equals(NextflowJson.json(json(root.resolve("context.json"),4_194_304)))||!pin(program,1_000_000_000,()->{}).equals(NfcoreEagerCaptureProfile.PROGRAM)||!utf8(bytes(launcher,1_048_576)).equals(NfcoreEagerCaptureProfile.launcher(layout.captured(material.relativize(program).toString()))))throw new IOException("Capture implementation/request/provider/runtime changed");};
            guard.verify();List<String> command=List.of(Path.of(System.getProperty("java.home"),"bin/java").toString(),"-Xmx"+recipe.heapMib()+"m","-XX:ActiveProcessorCount="+recipe.cpus(),"-cp",owned.resolve("adapter.jar").toString(),"org.jlinalg.cli.NfcoreCapturedToolsCli","--recipe",owned.resolve("engine-recipe.json").toString(),"--out",owned.resolve("engine").toString(),"--home",r.home().toString(),"--setup-report",r.setup().toString());
            try{NfcoreProcess.executeSession(command,containers.environment(),owned.resolve("engine-process"),owned,owned,recipe.process(),guard,()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Capture control interrupted");});}
            catch(IOException failure){Path process=owned.resolve("engine-process/process.json");if(Files.isRegularFile(process)){var ledger=object(json(process,67_108_864));if(ledger.containsKey("exit_code")&&integer(ledger.get("exit_code"),0,255)==3&&list(ledger.get("owned_live_after_cleanup")).isEmpty())throw new NextflowProcess.Unavailable("Original engine skipped a missing/forbidden prerequisite; inspect engine-process/process.stderr");}throw failure;}
            var engine=NfcoreEngineBundle.verify(owned.resolve("engine"),()->{});var audit=NfcoreEagerCaptureContracts.inspect(engine,r.limits());guard.verify();writeJson(owned.resolve("audit.json"),audit);
            writeJson(owned.resolve("CANDIDATE.json"),Map.of("schema_version",1,"status","PASS_PRIVATE_CAPTURE_SELECTED_SOURCE_OUTPUT_CONTRACTS","context",pin(owned.resolve("context.json"),4_194_304,()->{}),"engine_manifest",engine.manifest(),"audit",pin(owned.resolve("audit.json"),67_108_864,()->{}),"full_eager_workflow_admitted",false,"new_tool_credit",0));
            verify(owned,"CANDIDATE.json");guard.verify();Files.move(owned.resolve("CANDIDATE.json"),owned.resolve("CONTROL_COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);emit(out,"Original private capture execution and complete selected source-output contracts completed.\n"+ACTION);return 0;
        }catch(Exception|LinkageError|OutOfMemoryError failure){int code=failure instanceof NextflowProcess.Unavailable||failure instanceof NextflowRuntime.Unavailable?3:2;
            // Unsupported output profiles have the same explicit skip semantics as the standalone native audit.
            if(failure instanceof org.jlinalg.workflow.NfcoreEagerCaptureVcf.UnsupportedProfileException)code=3;
            emit(err,(code==3?"SKIP3 ANALYSIS SKIPPED: ":"FAIL2 NO CONTROL ADMITTED: ")+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{if(Files.exists(owned.resolve("CONTROL_COMPLETED.json")))Files.move(owned.resolve("CONTROL_COMPLETED.json"),owned.resolve("CONTROL-PREFINAL.json"));writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","error",failure.toString(),"required_action",ACTION));Files.writeString(owned.resolve("WARNINGS.md"),"\n\n"+failure+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);}catch(IOException extra){emit(err,"Retain failed private output; could not write all diagnostics: "+extra);}return code;
        }
    }
    static void validateRecipe(NextflowRecipe.Request recipe,Request r)throws IOException {
        if(!NfcoreEagerCaptureProfile.ENGINE.equals(recipe.profile()))throw new NextflowProcess.Unavailable("Require exact Nextflow21.04.1; no edition inferred");
        if(!recipe.requireTasks()||!recipe.workflow().entrypoint().equals("main.nf")||!recipe.workflow().configs().equals(List.of("nextflow.config","runtime/host.config"))||!recipe.workflow().profiles().equals(List.of("singularity")))throw new IOException("Require complete observed tasks and the exact original primary source/configuration/profile chain");
        if(recipe.tools().size()!=1||!recipe.tools().get(0).name().equals("singularity")||!recipe.tools().get(0).executable().equals(r.containerHome().resolve("bin/singularity")))throw new IOException("Require only the exact declared private singularity launcher");
        if(!recipe.sources().keySet().equals(Set.of("workflow","bundle","design","fasta","adapters","external_configs","gatk3_jar","gatk3_bin")))throw new IOException("Declare the complete selected capture material, design, reference, adapters, external configs and singleton private provider");
        Path material=recipe.sources().get("bundle");for(Path source:recipe.sources().values())if(!source.startsWith(material))throw new IOException("Every original capture resource must share the one declared captured material root");
        var params=object(recipe.parameters());NfcoreEagerCaptureProfile.parameters(params);
        for(var entry:Map.of("input","design","fasta","fasta","clip_adapters_list","adapters","custom_config_base","external_configs").entrySet())if(!NextflowJson.json(params.get(entry.getKey())).equals(NextflowJson.json(Map.of("$input",entry.getValue()))))throw new IOException("Require exact symbolic capture input alias: "+entry.getKey());
        if(!NextflowJson.json(params.get("outdir")).equals(NextflowJson.json(Map.of("$output",""))))throw new IOException("Require owned complete original publication directory");
        if(integer(params.get("max_cpus"),1,1024)>r.cpus())throw new IOException("Original task CPU maximum exceeds executor capacity");
        var outputs=new HashSet<String>();for(var output:recipe.outputs())if(output.kind().equals("directory")&&!output.allowEmpty())outputs.add(output.path());
        if(!outputs.equals(new HashSet<>(NfcoreEagerCaptureProfile.OUTPUTS))||recipe.outputs().size()!=outputs.size())throw new IOException("Require every complete selected original capture/QC/genotyping/bcftools output directory");
    }
    static Map<String,Pin> context(Path root)throws IOException {var result=new TreeMap<String,Pin>();for(String name:List.of("request.json","engine-recipe.json","image-set.json","private-provider.json","adapter.jar"))result.put(name,pin(root.resolve(name),name.endsWith(".jar")?1_000_000_000:4_194_304,()->{}));return result;}
    static void verify(Path root)throws IOException {verify(root,"CONTROL_COMPLETED.json");}
    private static void verify(Path root,String markerName)throws IOException {
        root=root.toAbsolutePath().normalize();directory(root);if(Files.exists(root.resolve("FAILURE.json")))throw new IOException("Failed private capture control admits no result");
        var marker=object(json(root.resolve(markerName),1_048_576));keys(marker,"schema_version","status","context","engine_manifest","audit","full_eager_workflow_admitted","new_tool_credit");integer(marker.get("schema_version"),1,1);
        if(!"PASS_PRIVATE_CAPTURE_SELECTED_SOURCE_OUTPUT_CONTRACTS".equals(marker.get("status"))||!Boolean.FALSE.equals(marker.get("full_eager_workflow_admitted"))||integer(marker.get("new_tool_credit"),0,0)!=0)throw new IOException("Private capture completion scope differs");
        if(!pin(root.resolve("context.json"),4_194_304,()->{}).equals(fingerprint(marker.get("context"),4_194_304))||!NextflowJson.json(context(root)).equals(NextflowJson.json(json(root.resolve("context.json"),4_194_304))))throw new IOException("Private capture saved implementation/request/provider changed");
        var d=object(json(root.resolve("request.json"),4_194_304));if(!Boolean.TRUE.equals(d.get("accepted_academic_noncommercial_terms")))throw new IOException("Private capture terms acceptance is absent");NfcoreEagerCaptureProfile.provider(object(json(root.resolve("private-provider.json"),1_048_576)),true);
        var engine=NfcoreEngineBundle.verify(root.resolve("engine"),()->{});if(!engine.manifest().equals(fingerprint(marker.get("engine_manifest"),67_108_864)))throw new IOException("Private original engine manifest differs");
        if(!pin(root.resolve("audit.json"),67_108_864,()->{}).equals(fingerprint(marker.get("audit"),67_108_864))||!NextflowJson.json(NfcoreEagerCaptureContracts.inspect(engine,NfcoreEagerCaptureProfile.limits(d.get("audit_limits")))).equals(NextflowJson.json(json(root.resolve("audit.json"),67_108_864))))throw new IOException("Complete private capture source/cohort/reference/VCF/stats semantic replay differs");
        String warnings=utf8(bytes(root.resolve("WARNINGS.md"),1_048_576));for(String required:List.of("SKIP3","FAIL2","out of GitHub","not yet qualified","Hash"))if(!warnings.contains(required))throw new IOException("Prominent private capture warnings/actions absent");
    }
    private static void copy(Path source,Path target,long maximum)throws IOException {if(!Files.isRegularFile(source,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Required original capture declaration/input is missing or unavailable: "+source);Pin before=pin(source,maximum,()->{});Files.copy(source,target);if(!pin(target,maximum,()->{}).equals(before)||!pin(source,maximum,()->{}).equals(before))throw new IOException("Capture declaration or producing implementation changed: "+source);}
    private static void emit(PrintStream out,String value){out.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8));}
}
