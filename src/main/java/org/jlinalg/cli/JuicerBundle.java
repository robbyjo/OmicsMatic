/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Immutable complete source evidence; native verification never reexecutes a Linux runtime. */
final class JuicerBundle {
    private JuicerBundle(){ }
    static final String SEAL="capture-files.json",KIND="PRIVATE_COMPLETE_ORIGINAL_JUICER16_CPU_BP_MAPS";
    static Pin producer(Runnable check)throws IOException {
        try{Path jar=Path.of(JuicerBundle.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(jar,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Use and retain the exact packaged producing JAR for Juicer execution and portable verification");return pin(jar,1000000000,check);}catch(java.net.URISyntaxException bad){throw new IOException("Producing JAR location unavailable",bad);}
    }
    static void finish(Path owned,Pin producing,Runnable check)throws IOException {
        Path saved=owned.resolve("bundle");var request=JuicerRequest.portable(saved.resolve("request.json"),saved);if(!producer(check).equals(producing))throw new IOException("Actual producing JAR changed during Juicer execution");
        writeJson(saved.resolve("producer.json"),Map.of("identity",producing,"retain_the_actual_producing_jar",true));
        writeJson(saved.resolve("verification-contract.json"),Map.of("kind",KIND,"profile",JuicerRuntime.LOCK_PIN,"same_producing_jar_required",true,"source_reexecuted_during_portable_verification",false,"hashes_authenticate_execution_history",false));
        var inventory=HicProBundle.inventory(saved,request.capacity(),check);writeJson(saved.resolve(SEAL),Map.of("schema_version",1,"kind",KIND,"files",inventory,"producer",producing));
        verify(saved,owned.resolve("post-capture-verification"),check);
    }
    static void verify(Path saved,Path scratch,Runnable initialCheck)throws IOException {
        directory(saved);directory(scratch.getParent());HicProIo.disjoint(saved,scratch);Files.createDirectory(scratch);
        try{
            var request=JuicerRequest.portable(saved.resolve("request.json"),saved);var c=request.capacity();Runnable check=HicProIo.bounded(scratch,c,initialCheck);Path sealFile=saved.resolve(SEAL);Pin sealPin=pin(sealFile,67108864,check);var seal=object(json(sealFile,67108864));keys(seal,"schema_version","kind","files","producer");integer(seal.get("schema_version"),1,1);
            if(!KIND.equals(seal.get("kind"))||!producer(check).equals(fingerprint(seal.get("producer"),1000000000)))throw new IOException("Use the identical retained producing JAR for this Juicer bundle");
            var before=HicProBundle.inventory(saved,c,check);HicProBundle.same(seal.get("files"),before,"Complete immutable Juicer bundle population/bytes differ");
            HicProBundle.same(json(saved.resolve("producer.json"),1048576),Map.of("identity",fingerprint(seal.get("producer"),1000000000),"retain_the_actual_producing_jar",true),"Saved Juicer producer declaration differs");
            HicProBundle.same(json(saved.resolve("verification-contract.json"),1048576),Map.of("kind",KIND,"profile",JuicerRuntime.LOCK_PIN,"same_producing_jar_required",true,"source_reexecuted_during_portable_verification",false,"hashes_authenticate_execution_history",false),"Saved Juicer verification contract differs");
            verifyInputs(saved,request,check);var binding=verifyBinding(saved);String runtime=text(binding.get("runtime_home"));unix(runtime);String locale=text(binding.get("locale_home"));unix(locale);
            var execution=object(json(saved.resolve("execution-root.json"),1048576));keys(execution,"root","source_workspace");String root=text(execution.get("root"));unix(root);if(!(root+"/workspace").equals(execution.get("source_workspace")))throw new IOException("Original Juicer workspace binding differs");
            var original=HicProOriginalFiles.read(saved.resolve("original"),saved.resolve("original-files.json"));if(!original.sourceRoot.equals(root+"/workspace"))throw new IOException("Original Juicer graph root differs");original.verify(c,check);
            var environment=Map.of("PATH",runtime+"/bin:/usr/bin:/bin","JAVA_HOME",runtime+"/java8/jdk8u514-b01","LOCPATH",locale,"LC_ALL","C","LANG","C","TZ","UTC","PYTHONDONTWRITEBYTECODE","1");var command=JuicerWorkflow.command(request,root,runtime);
            HicProBundle.same(json(saved.resolve("source-command.json"),4194304),Map.of("argv",command,"environment",environment,"whole_original_pipeline",true),"Original whole Juicer command/environment differs");
            String fasta=root+"/workspace/reference/fasta/"+request.fasta().getFileName(),sites=root+"/workspace/restriction-sites";
            HicProBundle.checkProcess(saved.resolve("processes/whole-reference-sites"),List.of("/usr/bin/python3",runtime+"/source/juicer-f866383d66f780d98de2c1267703b4d3473f6250/misc/generate_site_positions.py",request.enzyme(),request.genome(),fasta),sites,root,request.process());
            HicProBundle.checkProcess(saved.resolve("processes/whole-reference-index"),List.of(runtime+"/bin/bwa","index",fasta),root+"/workspace/reference/fasta",root,request.process());
            HicProBundle.checkProcess(saved.resolve("processes/whole-original-pipeline"),command,root+"/workspace/sample",root,request.process());
            var audit=JuicerFullAudit.run(original,request,scratch.resolve("native-audit"),check);boolean available=Boolean.TRUE.equals(audit.get("normalizations_admitted"));if(!Boolean.TRUE.equals(audit.get("raw_maps_nonempty"))||request.mode()==JuicerRequest.Mode.FASTQ_TO_NORMALIZED_BP_MAPS&&!available)throw new IOException("Empty raw map or unavailable requested normalization; no complete Juicer bundle admitted");HicProBundle.same(json(saved.resolve("native-audit/native-full-audit.json"),67108864),audit,"Recomputed complete native Juicer audit differs");
            HicProBundle.same(json(saved.resolve("analysis-status.json"),1048576),JuicerWorkflow.statuses(request,audit),"Saved Juicer per-analysis status differs");
            HicProBundle.same(json(saved.resolve("WORKFLOW-COMPLETED.json"),1048576),JuicerWorkflow.completion(request,available),"Saved Juicer workflow was not complete");
            original.verify(c,check);HicProBundle.same(before,HicProBundle.inventory(saved,c,check),"Original complete Juicer evidence changed during native verification");if(!pin(sealFile,67108864,check).equals(sealPin))throw new IOException("Saved Juicer evidence seal changed");
            writeJson(scratch.resolve("COMPLETED.json"),Map.of("status","PASS_IMMUTABLE_COMPLETE_NATIVE_JUICER_VERIFICATION","source_reexecuted",false,"all_original_bytes_unchanged",true,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
        }catch(IOException|RuntimeException failure){writeJson(scratch.resolve("FAILURE.json"),Map.of("status","FAIL2_NO_JUICER_BUNDLE_ADMISSION","cause",failure.toString(),"required_action",JuicerWorkflow.ACTION));throw failure;}
    }
    private static void verifyInputs(Path saved,JuicerRequest.Request request,Runnable check)throws IOException {
        var expected=new LinkedHashMap<String,String>();var original=JuicerRequest.raw(saved.resolve("request.json"));var reference=object(original.get("reference"));
        expected.put("inputs/fasta/"+request.fasta().getFileName(),text(reference.get("fasta")));expected.put("inputs/sizes/"+request.sizes().getFileName(),text(reference.get("chrom_sizes")));
        for(Object item:list(original.get("libraries"))){var library=object(item);for(String key:List.of("fastq_1","fastq_2")){String p=text(library.get(key));unix(p);expected.put("inputs/fastq/"+p.substring(p.lastIndexOf('/')+1),p);}}
        var identities=object(json(saved.resolve("input-identities.json"),16777216));if(!identities.keySet().equals(expected.keySet()))throw new IOException("Complete Juicer input identity population differs");
        for(var entry:expected.entrySet()){var row=object(identities.get(entry.getKey()));keys(row,"original","identity");if(!entry.getValue().equals(row.get("original"))||!pin(saved.resolve(entry.getKey()),request.capacity().fileBytes(),check).equals(fingerprint(row.get("identity"),request.capacity().fileBytes())))throw new IOException("Original Juicer input identity changed: "+entry.getKey());}
    }
    private static Map<?,?> verifyBinding(Path saved)throws IOException {
        if(!Arrays.equals(bytes(saved.resolve("runtime-profile.json"),2097152),JuicerRuntime.resource("LOCK.json")))throw new IOException("Saved original Juicer runtime profile differs");var binding=object(json(saved.resolve("runtime-binding.json"),4194304));
        if(!"BOUND_ORIGINAL_JUICER16_CPU11902".equals(binding.get("kind"))||!JuicerRuntime.LOCK_PIN.equals(fingerprint(binding.get("profile"),2097152)))throw new IOException("Saved Juicer runtime was unqualified");byte[] binder=JuicerRuntime.resource("bind_runtime.py");if(!new Pin(binder.length,sha(binder)).equals(fingerprint(binding.get("binder"),2097152)))throw new IOException("Saved original binder identity differs");
        var probes=list(binding.get("probes"));if(probes.size()!=3)throw new IOException("Incomplete Juicer version evidence");String[] names={"java8","bwa","juicer-tools"},markers={"1.8.0_514","0.7.17-r1188","Juicer Tools Version 1.19.02"};int[] exits={0,1,0};
        for(int i=0;i<3;i++){var row=object(probes.get(i));if(!names[i].equals(row.get("name"))||integer(row.get("exit_code"),-1,255)!=exits[i])throw new IOException("Original Juicer version evidence differs");var content=new StringBuilder();for(String kind:List.of("stdout","stderr")){Path p=saved.resolve(names[i]+'.'+kind);if(!fingerprint(row.get(kind),1048576).equals(pin(p,1048576,()->{})))throw new IOException("Original Juicer version bytes changed");content.append(utf8(bytes(p,1048576)));}if(content.indexOf(markers[i])<0)throw new IOException("Original Juicer version banner missing");}
        return binding;
    }
    private static void unix(String value)throws IOException {if(!value.matches("/[A-Za-z0-9_./-]+")||value.endsWith("/")||value.contains("/../")||value.contains("/./")||value.contains("//"))throw new IOException("Original canonical Juicer POSIX execution path required");}
}
