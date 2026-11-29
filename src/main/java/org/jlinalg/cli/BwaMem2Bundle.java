/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete private input/index/source evidence; original producer required, immutable portable native checks. */
final class BwaMem2Bundle {
    private BwaMem2Bundle() { }
    static Pin producer(Runnable cancellation)throws IOException {
        try{Path jar=Path.of(BwaMem2ToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(jar,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Use the packaged executable JAR and retain its exact bytes for BWA-MEM2 evidence verification");return pin(jar,1000000000,cancellation);}catch(java.net.URISyntaxException invalid){throw new IOException("Packaged BWA-MEM2 producer location unavailable",invalid);}
    }
    static void finish(Path root,BwaMem2Request.Request request,Runnable cancellation)throws IOException {
        Pin initial=fingerprint(json(root.resolve("producer.json"),100000),1000000000);if(!producer(cancellation).equals(initial))throw new IOException("Original producing JAR changed during BWA-MEM2 execution");
        writeJson(root.resolve("analysis-status.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_BWA_MEM2_"+request.mode(),"results_admitted",true,"original_release",request.release(),"original_reported_version",BwaMem2Runtime.version(request.release()).banner(),"whole_paper_or_biological_optimality_proved",false));
        writeJson(root.resolve("COMPLETED.json"),Map.of("status","COMPLETE_ORIGINAL_BWA_MEM2_SOURCE_AND_NATIVE_"+request.mode(),"original_release",request.release(),"producer",initial,"whole_paper_or_goal_complete",false));
        var files=BwaMem2Files.inventory(root,request.capacity(),Set.of("capture-files.json"),cancellation);writeJson(root.resolve("capture-files.json"),Map.of("schema_version",1,"kind","PRIVATE_COMPLETE_BWA_MEM2_EVIDENCE","producer",initial,"files",files,"authentication",false));BwaMem2Files.size(root,request.capacity().bundleBytes(),request.capacity().bundleMembers());
    }
    static void verify(Path saved,Path scratch,Runnable cancellation)throws IOException {
        directory(saved);directory(scratch.getParent());BwaMem2Files.disjoint(scratch,saved);Files.createDirectory(scratch);
        try {
            var request=BwaMem2Request.read(saved.resolve("request.json"));var c=request.capacity();var seal=object(json(saved.resolve("capture-files.json"),67108864));keys(seal,"schema_version","kind","producer","files","authentication");integer(seal.get("schema_version"),1,1);
            if(!"PRIVATE_COMPLETE_BWA_MEM2_EVIDENCE".equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("authentication"))||!producer(cancellation).equals(fingerprint(seal.get("producer"),1000000000)))throw new IOException("Saved BWA-MEM2 producer/seal differs; retain and use the exact original producing JAR, never refresh saved identities");
            Pin sealPin=pin(saved.resolve("capture-files.json"),67108864,cancellation);var before=BwaMem2Files.inventory(saved,c,Set.of("capture-files.json"),cancellation);if(!NextflowJson.json(before).equals(NextflowJson.json(seal.get("files"))))throw new IOException("Complete immutable BWA-MEM2 bundle bytes/member population differs");
            var completed=object(json(saved.resolve("COMPLETED.json"),100000));if(!("COMPLETE_ORIGINAL_BWA_MEM2_SOURCE_AND_NATIVE_"+request.mode()).equals(completed.get("status"))||!fingerprint(completed.get("producer"),1000000000).equals(producer(cancellation)))throw new IOException("Saved original BWA-MEM2 completion scope differs");
            var status=object(json(saved.resolve("analysis-status.json"),100000));if(!Boolean.TRUE.equals(status.get("results_admitted"))||!("COMPLETE_SCOPED_ORIGINAL_BWA_MEM2_"+request.mode()).equals(status.get("status")))throw new IOException("Saved BWA-MEM2 analysis was not admitted");
            runtimeMetadata(saved,request);String originalRoot=BwaMem2Request.path(object(json(saved.resolve("execution-root.json"),100000)).get("root"));
            checkProcess(saved.resolve("runtime-health"),List.of(request.runtime()+"/bwa-mem2","version"),originalRoot,request);BwaMem2Runtime.banner(saved.resolve("runtime-health/process.stdout"),BwaMem2Runtime.version(request.release()));
            var command=BwaMem2Workflow.command(request,originalRoot,request.runtime());checkProcess(saved.resolve("source-process"),command,originalRoot,request);
            var recordedCommand=object(json(saved.resolve("source-command.json"),4194304));var environment=Map.of("PATH","/usr/bin:/bin","LC_ALL","C","LANG","C","TZ","UTC","OMP_NUM_THREADS",Integer.toString(request.threads()));if(!strings(recordedCommand.get("argv")).equals(command)||!NextflowJson.json(recordedCommand.get("environment")).equals(NextflowJson.json(environment)))throw new IOException("Saved original source command/environment differs from complete typed request");
            Path fasta=saved.resolve("captures/reference.input"),prefix=saved.resolve("index/reference");
            if(request.mode().equals("INDEX")){if(!pin(fasta,c.fileBytes(),cancellation).equals(request.reference().pin()))throw new IOException("Saved complete original reference differs from original request");}
            else validateCapturedIndex(saved,request,cancellation);
            var reference=BwaMem2Reference.audit(fasta,prefix,c.reference(),cancellation);writeJson(scratch.resolve("native-reference.json"),reference.report());BwaMem2Files.equalJson(saved.resolve("native-reference.json"),reference.report(),c.fileBytes());
            if(request.mode().equals("INDEX")){
                var components=new TreeMap<String,Object>();for(String name:BwaMem2Files.COMPONENTS)components.put(name,BwaMem2Files.artifact("index/"+name,pin(saved.resolve("index/"+name),c.fileBytes(),cancellation)));
                BwaMem2Files.equalJson(saved.resolve("index-manifest.json"),Map.of("schema_version",1,"kind",BwaMem2Workflow.INDEX_KIND,"original_release",request.release(),"reference",BwaMem2Files.artifact("captures/reference.input",pin(fasta,c.fileBytes(),cancellation)),"components",components,"native_reference",BwaMem2Files.artifact("native-reference.json",pin(saved.resolve("native-reference.json"),c.fileBytes(),cancellation)),"producer",producer(cancellation)),c.fileBytes());
            }else {
                Path one=saved.resolve("captures/read1.input"),two=request.read2()==null?null:saved.resolve("captures/read2.input");if(!pin(one,c.fileBytes(),cancellation).equals(request.read1().pin())||two!=null&&!pin(two,c.fileBytes(),cancellation).equals(request.read2().pin()))throw new IOException("Saved complete original FASTQ bytes differ from request");
                var inspected=BwaMem2Fastq.inspect(one,two,c.input(),cancellation);BwaMem2Files.equalJson(saved.resolve("input-inspection.json"),inspected,c.fileBytes());
                var report=BwaMem2SamAudit.audit(saved.resolve("source-process/process.stdout"),one,two,prefix,reference,c.input(),c.sam(),request.alignment().audit(),cancellation);writeJson(scratch.resolve("native-alignment.json"),report);BwaMem2Files.equalJson(saved.resolve("native-alignment.json"),report,c.fileBytes());
                if(!pin(saved.resolve("alignment.sam"),c.fileBytes(),cancellation).equals(pin(saved.resolve("source-process/process.stdout"),c.fileBytes(),cancellation)))throw new IOException("Published SAM differs from entire original source stdout");
            }
            if(!NextflowJson.json(before).equals(NextflowJson.json(BwaMem2Files.inventory(saved,c,Set.of("capture-files.json"),cancellation)))||!sealPin.equals(pin(saved.resolve("capture-files.json"),67108864,cancellation)))throw new IOException("Original saved BWA-MEM2 evidence changed during portable native verification");
            writeJson(scratch.resolve("COMPLETED.json"),Map.of("status","PASS_COMPLETE_IMMUTABLE_BWA_MEM2_NATIVE_BUNDLE_VERIFICATION","source_reexecuted",false,"original_bundle_unchanged",true,"whole_goal_complete",false));
        }catch(IOException|RuntimeException failure){writeJson(scratch.resolve("FAILURE.json"),Map.of("status","FAIL2_NO_NATIVE_BUNDLE_ADMISSION","cause",failure.toString(),"required_action",BwaMem2ToolsCli.ACTION));throw failure;}
    }
    private static void runtimeMetadata(Path saved,BwaMem2Request.Request request)throws IOException {
        var p=object(json(saved.resolve("runtime.json"),1048576));var v=BwaMem2Runtime.version(request.release());if(!request.runtime().equals(p.get("root"))||!v.release().equals(p.get("selected_original_release"))||!v.sourceCommit().equals(p.get("original_source_commit"))||!v.banner().equals(p.get("expected_literal_program_and_SAM_version"))||!fingerprint(p.get("profile"),1048576).equals(BwaMem2Runtime.PROFILE)||!Boolean.FALSE.equals(p.get("hashes_authenticate_provenance"))||!Objects.equals(v.warning(),p.get("original_version_metadata_warning")))throw new IOException("Saved complete original runtime/release metadata differs");
        var expected=new TreeMap<String,Object>();v.files().forEach((name,payload)->expected.put(name,Map.of("bytes",payload.pin().bytes(),"sha256",payload.pin().sha256(),"mode",payload.mode())));if(!NextflowJson.json(expected).equals(NextflowJson.json(p.get("entire_original_payload"))))throw new IOException("Saved original dispatcher/SIMD/runtime population differs");
    }
    private static void checkProcess(Path folder,List<String> source,String root,BwaMem2Request.Request request)throws IOException {
        var p=object(json(folder.resolve("process.json"),67108864));var l=request.process();var command=new ArrayList<>(List.of("/usr/bin/setsid","/usr/bin/prlimit","--as="+l.addressSpaceBytes(),"--cpu="+l.cpuSeconds(),"--fsize="+l.fileBytes(),"--nofile="+l.openFiles(),"--"));command.addAll(source);
        if(!"completed-process-only".equals(p.get("status"))||integer(p.get("exit_code"),0,0)!=0||!strings(p.get("command")).equals(command)||!NextflowJson.json(p.get("limits")).equals(NextflowJson.json(l))||!list(p.get("owned_live_after_cleanup")).isEmpty()||!(root+"/work").equals(p.get("working_directory"))||!root.equals(p.get("workspace_root")))throw new IOException("Original bounded source process/cleanup evidence differs from typed execution plan");
    }
    private static void validateCapturedIndex(Path saved,BwaMem2Request.Request request,Runnable cancellation)throws IOException {
        var c=request.capacity();Path manifest=saved.resolve("bindings/index.json");if(!pin(manifest,c.fileBytes(),cancellation).equals(request.index().pin()))throw new IOException("Captured complete index manifest differs from explicitly trusted input");var p=object(json(manifest,16777216));
        if(!BwaMem2Workflow.INDEX_KIND.equals(p.get("kind"))||!request.release().equals(p.get("original_release")))throw new IOException("Captured whole index source release/kind differs");
        var ref=object(p.get("reference"));if(!"captures/reference.input".equals(ref.get("file"))||!pin(saved.resolve("captures/reference.input"),c.fileBytes(),cancellation).equals(fingerprint(ref,c.fileBytes())))throw new IOException("Captured complete indexed reference differs");
        var components=object(p.get("components"));if(!components.keySet().equals(Set.copyOf(BwaMem2Files.COMPONENTS)))throw new IOException("Captured index component population differs");for(String name:BwaMem2Files.COMPONENTS){var row=object(components.get(name));if(!("index/"+name).equals(row.get("file"))||!pin(saved.resolve("index/"+name),c.fileBytes(),cancellation).equals(fingerprint(row,c.fileBytes())))throw new IOException("Captured full index component differs");}
        var report=object(p.get("native_reference"));if(!pin(saved.resolve("bindings/index-native-reference.json"),c.fileBytes(),cancellation).equals(fingerprint(report,c.fileBytes())))throw new IOException("Captured original index native-reference report differs");
        BwaMem2Files.equalJson(saved.resolve("bindings/index-native-reference.json"),json(saved.resolve("native-reference.json"),(int)Math.min(c.fileBytes(),Integer.MAX_VALUE-8)),c.fileBytes());
    }
    static void admitReplay(Path saved,Path newRequest)throws IOException {
        var old=BwaMem2Request.read(saved.resolve("request.json"));var next=BwaMem2Request.read(newRequest);var a=new LinkedHashMap<Object,Object>(old.original());var b=new LinkedHashMap<Object,Object>(next.original());
        for(String key:List.of("runtime_root","reference","index","read1","read2")){a.remove(key);b.remove(key);}if(!NextflowJson.json(a).equals(NextflowJson.json(b)))throw new IOException("Replay requires every unchanged original scientific/capacity setting");
        for(var pair:List.of(new BwaMem2Request.Artifact[]{old.reference(),next.reference()},new BwaMem2Request.Artifact[]{old.index(),next.index()},new BwaMem2Request.Artifact[]{old.read1(),next.read1()},new BwaMem2Request.Artifact[]{old.read2(),next.read2()}))if(pair[0]==null?pair[1]!=null:pair[1]==null||!pair[0].pin().equals(pair[1].pin()))throw new IOException("Replay requires complete original reference/index-manifest/read bytes including every original field; no new identity or input subset");
    }
    static void compareReplay(Path original,Path replay,BwaMem2Request.Request request,Runnable cancellation)throws IOException {
        var c=request.capacity();if(request.mode().equals("INDEX")){for(String name:BwaMem2Files.COMPONENTS)if(!pin(original.resolve("index/"+name),c.fileBytes(),cancellation).equals(pin(replay.resolve("index/"+name),c.fileBytes(),cancellation)))throw new IOException("Fresh original index replay component bytes differ; preserve both full indices without changing expected data");}
        else if(!body(original.resolve("alignment.sam"),c,cancellation).equals(body(replay.resolve("alignment.sam"),c,cancellation)))throw new IOException("Fresh original alignment replay body bytes differ; preserve both full outputs and failed comparison");
        writeJson(replay.resolve("replay-comparison.json"),Map.of("status","PASS_FRESH_ORIGINAL_WHOLE_INPUT_REPLAY_DATA_COMPARISON","all_original_index_components_or_every_SAM_body_byte_equal",true,"source_header_paths_preserved_and_validated_separately",true,"whole_goal_complete",false));
    }
    private static Pin body(Path sam,BwaMem2Request.Capacity c,Runnable cancellation)throws IOException {
        MessageDigest digest;try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}long count=0;boolean body=false;
        try(var input=new BufferedInputStream(Files.newInputStream(sam,LinkOption.NOFOLLOW_LINKS))){for(;;){cancellation.run();var line=new ByteArrayOutputStream();int b;while((b=input.read())!=-1){if(line.size()>=c.lineBytes()+1L)throw new IOException("Complete replay SAM line exceeds capacity");line.write(b);if(b==10)break;}if(line.size()==0&&b<0)break;byte[] bytes=line.toByteArray();if(!body&&bytes[0]=='@')continue;body=true;if(bytes.length>c.fileBytes()-count)throw new IOException("Complete replay SAM data exceeds capacity");digest.update(bytes);count+=bytes.length;}}
        return new Pin(count,HexFormat.of().formatHex(digest.digest()));
    }
}
