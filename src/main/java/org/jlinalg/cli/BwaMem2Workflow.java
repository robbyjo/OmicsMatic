/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Genuine whole-input original BWA-MEM2 index/alignment, isolated bounded processes and native admission. */
final class BwaMem2Workflow {
    private BwaMem2Workflow() { }
    static final String INDEX_KIND="COMPLETE_ORIGINAL_BWA_MEM2_INDEX";
    static void execute(Path originalRequest,Path root,Runnable cancellation)throws IOException {
        BwaMem2Runtime.linux();directory(root);Pin requestPin=pin(originalRequest,4194304,cancellation);Files.copy(originalRequest,root.resolve("request.json"));if(!pin(root.resolve("request.json"),4194304,cancellation).equals(requestPin))throw new IOException("Original request changed while capturing");
        var request=BwaMem2Request.read(root.resolve("request.json"));var c=request.capacity();var runtime=BwaMem2Runtime.bind(Path.of(request.runtime()),request.release(),cancellation);BwaMem2Files.disjoint(root,runtime.root());
        Path captures=Files.createDirectory(root.resolve("captures")),index=Files.createDirectory(root.resolve("index")),work=Files.createDirectory(root.resolve("work"));
        var bound=new LinkedHashMap<Path,Pin>();bound.put(originalRequest,requestPin);bound.put(root.resolve("request.json"),requestPin);Path fasta=captures.resolve("reference.input"),prefix=index.resolve("reference");
        BwaMem2Reference.Result preparedReference=null;
        if(request.mode().equals("INDEX"))capture(request.reference(),fasta,request,root,bound,cancellation);
        else {
            var artifact=request.index();Path manifest=Path.of(artifact.file());BwaMem2Files.disjoint(root,manifest.getParent());if(!pin(manifest,c.fileBytes(),cancellation).equals(artifact.pin()))throw new IOException("Explicit complete index-manifest SHA256 differs");
            var input=object(json(manifest,16777216));keys(input,"schema_version","kind","original_release","reference","components","native_reference","producer");integer(input.get("schema_version"),1,1);
            if(!INDEX_KIND.equals(input.get("kind"))||!request.release().equals(input.get("original_release")))throw new IOException("Original index kind/release differs; no cross-version index substitution");
            Path parent=manifest.getParent();var ref=object(input.get("reference"));if(!"captures/reference.input".equals(ref.get("file")))throw new IOException("Original complete index reference binding differs");
            capture(new BwaMem2Request.Artifact(BwaMem2Files.owned(parent,ref.get("file")).toString(),fingerprint(ref,c.fileBytes())),fasta,request,root,bound,cancellation);
            var components=object(input.get("components"));if(!components.keySet().equals(Set.copyOf(BwaMem2Files.COMPONENTS)))throw new IOException("Missing/extra original complete index components; no BWT/PAC/reference subset");
            var actualComponents=new TreeSet<String>();try(var paths=Files.list(parent.resolve("index"))){for(Path path:paths.toList())actualComponents.add(path.getFileName().toString());}if(!actualComponents.equals(Set.copyOf(BwaMem2Files.COMPONENTS)))throw new IOException("Original index has missing/extra components, including possible ALT metadata; no file ignored or removed");
            for(String name:BwaMem2Files.COMPONENTS){var row=object(components.get(name));if(!("index/"+name).equals(row.get("file")))throw new IOException("Original index component binding differs");capture(new BwaMem2Request.Artifact(BwaMem2Files.owned(parent,row.get("file")).toString(),fingerprint(row,c.fileBytes())),index.resolve(name),request,root,bound,cancellation);}
            Path bindings=Files.createDirectory(root.resolve("bindings"));BwaMem2Files.copy(manifest,bindings.resolve("index.json"),artifact.pin(),c,root,cancellation);bound.put(manifest,artifact.pin());bound.put(bindings.resolve("index.json"),artifact.pin());
            var nativeReport=object(input.get("native_reference"));if(!"native-reference.json".equals(nativeReport.get("file")))throw new IOException("Original index native-reference report binding differs");capture(new BwaMem2Request.Artifact(BwaMem2Files.owned(parent,nativeReport.get("file")).toString(),fingerprint(nativeReport,c.fileBytes())),bindings.resolve("index-native-reference.json"),request,root,bound,cancellation);
            preparedReference=BwaMem2Reference.audit(fasta,prefix,c.reference(),cancellation);BwaMem2Files.equalJson(bindings.resolve("index-native-reference.json"),preparedReference.report(),c.fileBytes());
        }
        Path one=null,two=null;
        if(request.mode().equals("ALIGN")){
            one=captures.resolve("read1.input");capture(request.read1(),one,request,root,bound,cancellation);if(request.read2()!=null){two=captures.resolve("read2.input");capture(request.read2(),two,request,root,bound,cancellation);}
            writeJson(root.resolve("input-inspection.json"),BwaMem2Fastq.inspect(one,two,c.input(),cancellation));
        }
        writeJson(root.resolve("runtime.json"),runtime.report());writeJson(root.resolve("execution-root.json"),Map.of("root",root.toString(),"source_execution_installs_software",false));
        var environment=Map.of("PATH","/usr/bin:/bin","LC_ALL","C","LANG","C","TZ","UTC","OMP_NUM_THREADS",Integer.toString(request.threads()));
        NextflowProcess.Check phase=()->{cancellation.run();runtime.verify(cancellation);for(var item:bound.entrySet())if(!pin(item.getKey(),Math.max(c.fileBytes(),4194304),cancellation).equals(item.getValue()))throw new IOException("Original/captured BWA-MEM2 request/reference/read/index changed during analysis");};
        if(!Files.isExecutable(Path.of("/usr/bin/setsid"))||!Files.isExecutable(Path.of("/usr/bin/prlimit"))||!Files.isDirectory(Path.of("/proc")))throw new NextflowProcess.Unavailable("Required permitted Linux process/session/resource controls are unavailable. Supply the supported environment separately or skip dependent BWA-MEM2 analysis.");
        try{NfcoreProcess.executeSession(List.of(runtime.binary().toString(),"version"),environment,root.resolve("runtime-health"),work,root,request.process(),phase,cancellation);}catch(IOException unavailable){
            Path error=root.resolve("runtime-health/process.stderr");String detail=Files.isRegularFile(error)?utf8(bytes(error,1048576)).toLowerCase(Locale.ROOT):"";
            if(detail.contains("error while loading shared libraries")||detail.contains("no such file or directory")||detail.contains("exec format error")||detail.contains("permission denied")||detail.contains("illegal instruction")){var skip=new NextflowProcess.Unavailable("Exact original BWA-MEM2 runtime cannot execute under the permitted current OS/CPU/dependencies. Inspect runtime-health/process.stderr, complete permitted setup separately or skip alignment; no program patched or version substituted.");skip.initCause(unavailable);throw skip;}throw unavailable;
        }
        BwaMem2Runtime.banner(root.resolve("runtime-health/process.stdout"),runtime.version());
        List<String> command=command(request,root,runtime.root().toString());writeJson(root.resolve("source-command.json"),Map.of("argv",command,"environment",environment));
        var source=NfcoreProcess.executeSession(command,environment,root.resolve("source-process"),work,root,request.process(),phase,cancellation);
        if(source.exitCode()!=0||!source.ownedLiveAfterCleanup().isEmpty())throw new IOException("Original BWA-MEM2 source process did not finish cleanly; no analysis admitted");
        var reference=preparedReference==null?BwaMem2Reference.audit(fasta,prefix,c.reference(),cancellation):preparedReference;writeJson(root.resolve("native-reference.json"),reference.report());
        if(request.mode().equals("INDEX")){
            var components=new TreeMap<String,Object>();for(String name:BwaMem2Files.COMPONENTS)components.put(name,BwaMem2Files.artifact("index/"+name,pin(index.resolve(name),c.fileBytes(),cancellation)));
            writeJson(root.resolve("index-manifest.json"),Map.of("schema_version",1,"kind",INDEX_KIND,"original_release",request.release(),"reference",BwaMem2Files.artifact("captures/reference.input",pin(fasta,c.fileBytes(),cancellation)),"components",components,"native_reference",BwaMem2Files.artifact("native-reference.json",pin(root.resolve("native-reference.json"),c.fileBytes(),cancellation)),"producer",BwaMem2Bundle.producer(cancellation)));
        }else {
            var report=BwaMem2SamAudit.audit(source.stdout(),one,two,prefix,reference,c.input(),c.sam(),request.alignment().audit(),cancellation);writeJson(root.resolve("native-alignment.json"),report);
            // Both names retain the identical complete original stdout; an owned
            // hard link saves physical space where the filesystem supports it.
            try{Files.createLink(root.resolve("alignment.sam"),source.stdout());}catch(IOException|UnsupportedOperationException unsupported){BwaMem2Files.copyBytes(source.stdout(),root.resolve("alignment.sam"),pin(source.stdout(),c.fileBytes(),cancellation),c,root,cancellation);}
        }
        phase.verify();BwaMem2Files.size(root,c.bundleBytes(),c.bundleMembers());
        writeJson(root.resolve("WORKFLOW-COMPLETED.json"),Map.of("status","ORIGINAL_SOURCE_AND_NATIVE_COMPLETE_PENDING_BUNDLE_ADMISSION","results_admitted",false,"original_release",request.release(),"original_reported_version",runtime.version().banner(),"whole_paper_or_biological_optimality_proved",false));
        String warning="# BWA-MEM2 WARNINGS AND REQUIRED ACTIONS\n\n"+(runtime.version().warning()==null?"":runtime.version().warning()+"\n\n")+"The complete original reference/index and reads are retained. Original source name trimming (/any terminal digit), case/unknown-base projection and confidence tags remain source behavior. Native audits check complete original representation, every CIGAR/NM/MD cell and multiplicity; they do not recompute AS/XS/SA/MAPQ or establish optimal/unique biological mapping. Original unknown reference symbols are indexed with source seed11 filler, which is not biological sequence. Inspect native-reference.json, native-alignment.json when present, all original stderr and every unmapped/secondary/unreported field before interpretation. No trimming, deduplication, genotype calling, sex-specific reference construction or ALT-aware postprocessing is inferred.\n\n"+BwaMem2ToolsCli.ACTION+"\n";
        Files.writeString(root.resolve("WARNINGS.md"),warning,StandardOpenOption.CREATE_NEW);
    }
    private static void capture(BwaMem2Request.Artifact artifact,Path destination,BwaMem2Request.Request request,Path root,Map<Path,Pin> bound,Runnable cancellation)throws IOException {Path file=Path.of(artifact.file());BwaMem2Files.copy(file,destination,artifact.pin(),request.capacity(),root,cancellation);bound.put(file,artifact.pin());bound.put(destination,artifact.pin());}
    static List<String> command(BwaMem2Request.Request request,Path executionRoot,String runtime){return command(request,executionRoot.toString(),runtime);}
    static List<String> command(BwaMem2Request.Request request,String executionRoot,String runtime){
        String prefix=executionRoot+"/index/reference";var command=new ArrayList<>(List.of(runtime+"/bwa-mem2"));
        if(request.mode().equals("INDEX"))command.addAll(List.of("index","-p",prefix,executionRoot+"/captures/reference.input"));
        else {var a=request.alignment();command.addAll(List.of("mem","-t",Integer.toString(request.threads()),"-R",a.readGroup()));if(a.softClip())command.add("-Y");if(a.shorterSecondary())command.add("-M");if(a.seedLength()!=null)command.addAll(List.of("-k",a.seedLength().toString()));if(a.minimumScore()!=null)command.addAll(List.of("-T",a.minimumScore().toString()));if(a.insertSize()!=null)command.addAll(List.of("-I",String.join(",",a.insertSize())));command.add(prefix);command.add(executionRoot+"/captures/read1.input");if(request.read2()!=null)command.add(executionRoot+"/captures/read2.input");}
        return List.copyOf(command);
    }
}
