/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.channels.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Immutable new-cohort execution, complete source graph and selected scientific output admission. */
final class NfcoreHic210Workflow {
    private NfcoreHic210Workflow(){ }
    static Map<String,String> context(boolean conda) {
        var paths=new LinkedHashMap<String,String>();
        paths.put("request","request.json");
        paths.put("prepared","prepared.json");
        paths.put("recipe","engine-recipe.json");
        paths.put("materialized_index","materialized-index.json");
        paths.put("implementation","adapter.jar");
        if (conda) {
            paths.put("environment_set","materialized/conda-environment-set.json");
        } else {
            paths.put("supplied_image_set","supplied-image-set.json");
            paths.put("owned_image_set","image-set.json");
        }
        return paths;
    }

    private static NextflowProcess.Check guard(Path root, NfcoreHic210Request.Request request,
            Path admission, NextflowRecipe.Request recipe, boolean probe) throws IOException {
        if (request.conda()) {
            var set=NfcoreHic210Conda.read(root.resolve("materialized/conda-environment-set.json"),request);
            set.verifyInstalled(root);
            if (probe) set.health(admission,recipe.process());
            return () -> set.verifyInstalled(root);
        }
        var set=new NfcoreContainerSet(Path.of(request.containerHome()),root.resolve("image-set.json"),admission,
                recipe.process(),NfcoreHic210Profile.RESOURCE+"IMAGES.json",NfcoreHic210Profile.IMAGES);
        if (probe) set.health();
        return set::verify;
    }
    static Path run(Path suppliedRoot,Path request,Path home,Path setup,boolean resume)throws Exception{
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowRuntime.Unavailable("Hi-C execution requires x86_64 Linux Java; portable --verify is available on Windows");Path root=suppliedRoot.toAbsolutePath().normalize();if(root.toString().indexOf(':')>=0)throw new NextflowRuntime.Unavailable("Use a new native Linux session path without colon bind separators");for(String part:root.toString().substring(1).split("/"))NfcoreHic210Request.token(part,"session path component");if(!resume){NfcoreEngineWorkflow.create(root);Files.createDirectory(root.resolve("attempts"));}else directory(root);
        try(var channel=FileChannel.open(root.resolve(".session.lock"),StandardOpenOption.CREATE,StandardOpenOption.WRITE)){
            FileLock lock;try{lock=channel.tryLock();}catch(OverlappingFileLockException busy){throw new IOException("Hi-C session already has a live owner",busy);}if(lock==null)throw new IOException("Hi-C session already has a live owner");try(lock){return locked(root,request,home,setup,resume);}
        }
    }
    private static Path locked(Path root,Path supplied,Path home,Path setup,boolean resume)throws Exception{
        int number=1;if(resume){var prior=latest(root);if("RUNNING".equals(prior.get("status")))throw new IOException("Prior Hi-C attempt is live/indeterminate; inspect actual owned processes and preserve it");if(!Files.exists(root.resolve("init.json")))throw new IOException("Incomplete Hi-C initialization needs NEW paths; preserve the failed attempt");number=Math.addExact(Integer.parseInt(text(prior.get("attempt"))),1);}if(number>999999)throw new IOException("Hi-C attempt capacity exceeded");String id=String.format(Locale.ROOT,"%06d",number);Path attempt=Files.createDirectory(root.resolve("attempts").resolve(id));latest(root,id,"RUNNING");String phase="capture request and producing JAR";
        try{
            Path jar=executable();Pin implementation=pin(jar,1000000000L,()->{});if(!resume){copy(supplied,root.resolve("request.json"),4194304);copy(jar,root.resolve("adapter.jar"),1000000000L);}phase="validate complete cohort and exact prerequisites";var r=NfcoreHic210Request.read(root.resolve("request.json"));if(home==null||setup==null)throw new NextflowRuntime.Unavailable("Exact managed Nextflow22.10.6 home and completed setup report are required; complete permitted separate setup or retain the skip");var managed=NextflowRuntime.open(home,NfcoreHic210Profile.ENGINE,setup,()->{});for(Path external:List.of(managed.home(),managed.report(),Path.of(r.conda() ? r.condaHome() : r.containerHome())))if(root.startsWith(external)||external.startsWith(root))throw new IOException("Hi-C owned session and exact runtimes/reports must be disjoint");NextflowRecipe.Request recipe;
            if(!resume){phase="verify source/images and capture every original input";recipe=NfcoreHic210Prepare.prepare(root,r,Files.createDirectory(attempt.resolve("runtime-admission")));var init=new LinkedHashMap<String,Object>();init.put("schema_version",r.conda()?2:1);init.put("pipeline_profile",NfcoreHic210Profile.ID);for(var entry:context(r.conda()).entrySet())init.put(entry.getKey(),pin(root.resolve(entry.getValue()),entry.getKey().equals("implementation")?1000000000L:67108864L,()->{}));writeJson(root.resolve("init.json"),init);}
            else{verifyContext(root,implementation);recipe=NextflowRecipe.read(root.resolve("engine-recipe.json"));if(!NextflowJson.json(NfcoreRnasplice104Prepare.materializedIndex(root.resolve("materialized"),recipe.capture().fileBytes())).equals(NextflowJson.json(json(root.resolve("materialized-index.json"),67108864))))throw new IOException("Captured Hi-C materialization changed; resume does not recapture originals");guard(root,r,Files.createDirectory(attempt.resolve("runtime-admission")),recipe,true);}
            var runtimeGuard=guard(root,r,Files.createDirectory(attempt.resolve("runtime-guard")),recipe,false);
            NextflowProcess.Check integrity=()->{managed.verify(()->{});runtimeGuard.verify();if(!pin(jar,1000000000L,()->{}).equals(implementation))throw new IOException("Running Hi-C implementation changed");verifyContext(root,implementation);};integrity.verify();phase="execute complete original Hi-C graph";Path engine=root.resolve("engine");boolean completed=resume&&Files.exists(engine.resolve("latest.json"))&&"COMPLETED".equals(NfcoreEngineWorkflow.readLatest(engine).get("status"));
            if(!completed){var command=new ArrayList<>(List.of(Path.of(System.getProperty("java.home"),"bin/java").toString(),"-Xmx"+recipe.heapMib()+"m","-XX:ActiveProcessorCount="+recipe.cpus(),"-cp",jar.toString(),"org.jlinalg.cli.NfcoreEngineToolsCli"));if(resume&&Files.exists(engine.resolve("session.json")))command.addAll(List.of("--resume",engine.toString()));else{if(Files.exists(engine))throw new IOException("Partial original engine initialization needs NEW paths");command.addAll(List.of("--recipe",root.resolve("engine-recipe.json").toString(),"--out",engine.toString()));}command.addAll(List.of("--home",home.toString(),"--setup-report",setup.toString()));Path launch=attempt.resolve("engine-process");
                try{NfcoreProcess.executeSession(command,Map.of("PATH","/usr/bin:/bin","LANG","C.UTF-8","LC_ALL","C.UTF-8","TZ","UTC"),launch,root,root,recipe.process(),integrity,()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Hi-C execution interrupted");});}
                catch(IOException failure){if(Files.exists(launch.resolve("process.json"))){var ledger=object(json(launch.resolve("process.json"),67108864));if(ledger.containsKey("exit_code")&&integer(ledger.get("exit_code"),0,255)==3&&list(ledger.get("owned_live_after_cleanup")).isEmpty())throw new NextflowProcess.Unavailable("Original Hi-C engine reported a missing/forbidden exact prerequisite; skip analysis and inspect engine-process/process.stderr");}throw failure;}
            }
            phase="verify complete original engine and materialization";var verified=NfcoreEngineBundle.verify(engine,()->{});var files=new NfcoreHic210Files(verified);var materialization=files.materialization(object(json(root.resolve("materialized-index.json"),67108864)),r,root.toString());phase="export all selected original Cooler arrays";NfcoreHic210Export.run(root,attempt,r,files,recipe,integrity);phase="recompute complete FASTQ, pairing, mapping and raw matrices";var scientific=NfcoreHic210Audit.run(files,r,attempt.resolve("native-export"));writeJson(attempt.resolve("audit.json"),Map.of("materialization",materialization,"scientific",scientific));
            Files.writeString(attempt.resolve("WARNINGS.md"),"# Original HiC2.1.0: complete selected graph and source-output contracts\n\n"+NfcoreHic210ToolsCli.ACTION+"\n\n"+utf8(bytes(verified.attempt().resolve("WARNINGS.md"),1048576)),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);phase="semantic replay and atomic finalization";integrity.verify();writeJson(attempt.resolve("report.json"),Map.of("schema_version",1,"pipeline_profile",NfcoreHic210Profile.ID,"producer_root",root.toString(),"engine_manifest",verified.manifest(),"engine_attempt",verified.attempt().getFileName().toString(),"implementation",implementation,"complete_selected_original_graph_executed",true,"independent_all_fits_certified",false,"whole_paper_reproduced",false));NfcoreHic210Bundle.finish(root,id);integrity.verify();latest(root,id,"COMPLETED");return attempt;
        }catch(Exception|LinkageError|OutOfMemoryError failure){
            int code=exit(failure);String status=code==3?"SKIP3":"FAIL2";try{if(Files.exists(attempt.resolve("COMPLETED.json")))Files.move(attempt.resolve("COMPLETED.json"),attempt.resolve("COMPLETED-PREFINAL.json"));var stack=new StringWriter();failure.printStackTrace(new PrintWriter(stack));Files.writeString(attempt.resolve("failure.stacktrace"),stack.toString(),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);writeJson(attempt.resolve("FAILURE.json"),Map.of("status",status,"exit_code",code,"phase",phase,"error",failure.toString(),"stacktrace","failure.stacktrace","required_action",NfcoreHic210ToolsCli.ACTION));if(Files.exists(attempt.resolve("WARNINGS.md")))Files.move(attempt.resolve("WARNINGS.md"),attempt.resolve("WARNINGS-PREFINAL.md"));Files.writeString(attempt.resolve("WARNINGS.md"),"# "+status+" - NO RESULT ADMITTED\n\nPhase: "+phase+"\n\n"+failure+"\n\n"+NfcoreHic210ToolsCli.ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);latest(root,id,status);}catch(IOException diagnostic){failure.addSuppressed(diagnostic);}String message="During "+phase+": "+failure+". Inspect "+attempt.resolve("FAILURE.json")+" and failure.stacktrace; no complete result admitted.";if(code==3)throw new NextflowRuntime.Unavailable(message);throw new IOException(message,failure);
        }
    }
    static int exit(Throwable t){return t instanceof NextflowRuntime.Unavailable||t instanceof NextflowProcess.Unavailable||t instanceof java.nio.file.AccessDeniedException?3:2;}
    static void verifyContext(Path root,Pin implementation)throws IOException {
        var init=object(json(root.resolve("init.json"),1048576));
        var request=NfcoreHic210Request.read(root.resolve("request.json"));
        if (!NfcoreHic210Profile.ID.equals(init.get("pipeline_profile"))
                || integer(init.get("schema_version"),1,2)!=(request.conda()?2:1)
                || !fingerprint(init.get("implementation"),1000000000L).equals(implementation))
            throw new IOException("Hi-C context/producing JAR differs");
        var context=context(request.conda());
        var expected=new HashSet<String>(context.keySet());
        expected.addAll(Set.of("schema_version","pipeline_profile"));
        if(!init.keySet().equals(expected))throw new IOException("Hi-C complete context census differs");
        for (var entry:context.entrySet()) {
            long limit=entry.getKey().equals("implementation")?1000000000L:67108864L;
            if (!pin(root.resolve(entry.getValue()),limit,()->{}).equals(fingerprint(init.get(entry.getKey()),limit)))
                throw new IOException("Captured Hi-C context changed: "+entry.getKey());
        }
    }
    private static Path executable()throws Exception{Path p=Path.of(NfcoreHic210Workflow.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();if(!Files.isRegularFile(p)||!p.getFileName().toString().endsWith(".jar"))throw new NextflowRuntime.Unavailable("Use the packaged self-contained producing JAR for Hi-C execution");return p;}
    private static void copy(Path from,Path to,long maximum)throws IOException{if(from==null||!Files.exists(from))throw new NextflowRuntime.Unavailable("Required exact Hi-C input is absent: "+from);Pin before=pin(from,maximum,()->{});Files.copy(from,to);if(!pin(to,maximum,()->{}).equals(before)||!pin(from,maximum,()->{}).equals(before))throw new IOException("Hi-C input changed during complete capture");}
    static Map<?,?> latest(Path root)throws IOException{var value=object(json(root.resolve("latest.json"),1048576));keys(value,"attempt","status");String id=text(value.get("attempt"));if(!id.matches("[0-9]{6}"))throw new IOException("Invalid Hi-C latest attempt ID");String newest="";try(var stream=Files.list(directory(root.resolve("attempts")))){for(Path p:stream.toList()){directory(p);String name=p.getFileName().toString();if(!name.matches("[0-9]{6}"))throw new IOException("Unexpected Hi-C attempt entry");if(name.compareTo(newest)>0)newest=name;}}if(!id.equals(newest))throw new IOException("Latest Hi-C pointer omits a newer retained attempt; no fallback to earlier success");return value;}
    private static void latest(Path root,String id,String status)throws IOException{Path staged=root.resolve("latest.new.json");writeJson(staged,Map.of("attempt",id,"status",status));Files.move(staged,root.resolve("latest.json"),StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING);}
}
