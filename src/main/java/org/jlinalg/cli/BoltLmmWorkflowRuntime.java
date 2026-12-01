/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact original-control providers, separate binding and owned-process execution. */
final class BoltLmmWorkflowRuntime {
    private BoltLmmWorkflowRuntime() { }
    static final String PROFILE="BOLT_LMM_UNMODIFIED_DISTRIBUTIONS_X64_V1";
    static final List<String> RESOURCES=List.of("source-lock.json","providers.json","prepare_reference_runtime.py");
    static byte[] resource(String name) throws IOException {
        if(!RESOURCES.contains(name)) throw new IOException("Unknown packaged BOLT resource");
        try(var in=BoltLmmWorkflowRuntime.class.getResourceAsStream("/org/jlinalg/omics/bolt-lmm-workflow/"+name)) {
            if(in==null) throw new IOException("Packaged BOLT runtime resource missing: "+name);
            return in.readAllBytes();
        }
    }
    static Map<?,?> lock() throws IOException { return object(SimpleJson.parse(utf8(resource("source-lock.json")))); }
    static Pin resourcePin(String name) throws IOException { byte[] raw=resource(name); return new Pin(raw.length,sha(raw)); }
    static Map<String,Pin> resourcePins() throws IOException {
        var result=new TreeMap<String,Pin>(); for(String name:RESOURCES) result.put(name,resourcePin(name)); return result;
    }
    static void export(Path root) throws IOException {
        for(String name:RESOURCES) Files.write(root.resolve(name),resource(name),StandardOpenOption.CREATE_NEW);
    }
    static void same(Object expected,Object actual,String message) throws IOException {
        if(!NextflowJson.json(expected).equals(NextflowJson.json(actual))) throw new IOException(message);
    }
    static String system() throws IOException {
        if(!System.getProperty("os.name","").equals("Linux") || !Set.of("amd64","x86_64").contains(System.getProperty("os.arch","")))
            throw new BoltLmmWorkflowData.Unavailable("Original BOLT association/binding requires a permitted Linux x86_64 host; native saved verification is portable. Keep local WSL disabled");
        return "Linux";
    }
    static Map<?,?> build(Object value) throws IOException {
        var b=object(value); keys(b,"schema_version","profile","edition","system","architecture","archive","provider","runtime_files",
            "reference_files","source_build","source_archive","source_files","academic_noncommercial_acknowledged","original_files_modified",
            "fingerprints_establish_authenticity","help_probe","association_executed","runtime_qualified","whole_goal_complete");
        integer(b.get("schema_version"),1,1);
        if(!PROFILE.equals(b.get("profile")) || !"Linux".equals(b.get("system")) || !"x86_64".equals(b.get("architecture")))
            throw new BoltLmmWorkflowData.Unavailable("Unsupported original BOLT build profile/platform");
        String edition=text(b.get("edition"));
        var source=object(object(lock().get("editions")).get(edition));
        var providers=object(SimpleJson.parse(utf8(resource("providers.json"))));
        var expected=object(object(providers.get("providers")).get(edition));
        if(!expected.get("provider").equals(b.get("provider")))
            throw new BoltLmmWorkflowData.Unavailable("BOLT provider is outside the tested original controls. The2.3.4 MKL prebuilt crashes on tested hosts; explicitly prepare the unmodified GNU/OpenBLAS provider and bind it separately. No automatic fallback");
        same(object(lock().get("archives")).get(edition),b.get("archive"),"Complete BOLT distribution identity differs");
        same(object(lock().get("archives")).get(text(source.get("source_archive_key"))),b.get("source_archive"),"Original BOLT source-archive identity differs");
        same(source.get("source_files"),b.get("source_files"),"Original complete BOLT source identity differs");
        same(expected.get("runtime_files"),b.get("runtime_files"),"Exact BOLT runtime/library provider differs; do not refresh fingerprints to admit a changed build");
        same(expected.get("source_build"),b.get("source_build"),"Original GNU/OpenBLAS source recipe/compiler/native dependencies differ from the tested provider");
        for(String flag:List.of("original_files_modified","fingerprints_establish_authenticity","association_executed","runtime_qualified","whole_goal_complete"))
            if(!Boolean.FALSE.equals(b.get(flag))) throw new IOException("Prepared BOLT build scope differs: "+flag);
        if(edition.equals("2.1") && !Boolean.TRUE.equals(b.get("academic_noncommercial_acknowledged")))
            throw new BoltLmmWorkflowData.Unavailable("The exact private historical2.1 binary requires the explicit academic noncommercial acknowledgement");
        if(!(b.get("academic_noncommercial_acknowledged") instanceof Boolean)) throw new IOException("BOLT licence acknowledgement must be explicit");
        var refs=object(b.get("reference_files")); var allowed=object(source.get("reference_files"));
        for(var e:refs.entrySet()) { if(!allowed.containsKey(e.getKey())) throw new IOException("Unlocked BOLT reference member"); same(allowed.get(e.getKey()),e.getValue(),"BOLT reference identity differs"); }
        var probe=object(b.get("help_probe")); keys(probe,"exit","stdout","stderr"); integer(probe.get("exit"),0,0);
        fingerprint(probe.get("stdout"),16_777_216); fingerprint(probe.get("stderr"),16_777_216);
        return b;
    }
    static Map<?,?> binding(Path file,boolean live) throws IOException {
        var b=object(json(file,8_388_608)); keys(b,"schema_version","profile","system","edition","runtime_root","resources","build","scope");
        integer(b.get("schema_version"),1,1);
        if(!PROFILE.equals(b.get("profile")) || !"Linux".equals(b.get("system"))) throw new BoltLmmWorkflowData.Unavailable("Unsupported BOLT runtime binding");
        var source=build(b.get("build"));
        if(!source.get("edition").equals(b.get("edition"))) throw new IOException("BOLT binding/build edition differs");
        same(resourcePins(),b.get("resources"),"Saved BOLT runtime resources differ");
        text(b.get("runtime_root")); text(b.get("scope")); if(live) system();
        return b;
    }
    static final class Context {
        final Path root,executable;
        final String edition;
        final Map<?,?> metadata;
        private final Map<Path,Pin> files=new LinkedHashMap<>();
        private final Map<Path,String> stamps=new LinkedHashMap<>();
        private long checked;
        Context(Path binding) throws IOException {
            if(!Files.isRegularFile(binding,LinkOption.NOFOLLOW_LINKS)) throw new BoltLmmWorkflowData.Unavailable("BOLT binding is missing; separately prepare the permitted exact runtime and bind it");
            var b=binding(binding,true); metadata=build(b.get("build")); edition=text(b.get("edition"));
            root=BoltLmmWorkflowData.path(b.get("runtime_root"),null); directory(root); executable=root.resolve("bolt");
            for(String group:List.of("runtime_files","reference_files")) for(var e:object(metadata.get(group)).entrySet())
                files.put(root.resolve(member(text(e.getKey()))),fingerprint(e.getValue(),Long.MAX_VALUE/4));
            if(metadata.get("source_build")!=null) for(var e:object(object(metadata.get("source_build")).get("dynamic_dependencies")).entrySet())
                files.put(BoltLmmWorkflowData.path(e.getKey(),null),fingerprint(e.getValue(),Long.MAX_VALUE/4));
            for(Path file:files.keySet()) {
                if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS) || !file.toRealPath().equals(file))
                    throw new BoltLmmWorkflowData.Unavailable("Exact BOLT executable/library/reference is unavailable: "+file);
                stamps.put(file,stamp(file));
            }
            if(!Files.isExecutable(executable)) throw new BoltLmmWorkflowData.Unavailable("Bound BOLT executable is forbidden");
            full();
        }
        void full() throws IOException { for(var e:files.entrySet()) if(!pin(e.getKey(),Long.MAX_VALUE/4,()->{}).equals(e.getValue())) throw new IOException("Bound original BOLT binary/library/reference changed: "+e.getKey()); }
        void quick() throws IOException {
            if(System.nanoTime()-checked<1_000_000_000L) return; checked=System.nanoTime();
            for(var e:stamps.entrySet()) if(!e.getValue().equals(stamp(e.getKey()))) throw new IOException("Bound original BOLT runtime changed during execution: "+e.getKey());
        }
    }
    private static String stamp(Path file) throws IOException {
        var a=Files.readAttributes(file,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
        if(!a.isRegularFile() || !file.toRealPath().equals(file)) throw new IOException("Bound BOLT member is no longer a canonical regular file");
        return a.size()+"/"+a.lastModifiedTime()+"/"+a.fileKey();
    }
    static Map<String,String> environment(Path executable,int threads) {
        return Map.of("PATH",executable.getParent()+":/usr/bin:/bin","LC_ALL","C","LANG","C","TZ","UTC",
            "OMP_NUM_THREADS",Integer.toString(threads),"MKL_NUM_THREADS",Integer.toString(threads),"OPENBLAS_NUM_THREADS","1");
    }
    static int execute(Path executable,List<String> command,Path folder,int threads,Map<String,Object> limits,
                       Map<String,Object> process,ScenicWorkflowProcess.Check check) throws Exception {
        try { return ScenicWorkflowProcess.execute(command,environment(executable,threads),folder,limits,process,check); }
        catch(ScenicWorkflowContracts.Unavailable failure) { throw new BoltLmmWorkflowData.Unavailable("Original BOLT executable cannot start or is forbidden; skip dependent analyses",failure); }
        catch(IOException failure) { throw new IOException(failure.getMessage().replace("SCENIC","BOLT-LMM").replace("Declared Python","Declared BOLT executable"),failure); }
    }
    static boolean banner(String text,String edition) { return Pattern.compile("BOLT-LMM, v"+Pattern.quote(edition)+"(?![0-9.])").matcher(text).find(); }
    static void bind(Path runtime,Path record,Path out) throws Exception {
        system(); runtime=runtime.toAbsolutePath().normalize(); record=record.toAbsolutePath().normalize();
        if(!Files.isRegularFile(runtime,LinkOption.NOFOLLOW_LINKS) || !Files.isRegularFile(record,LinkOption.NOFOLLOW_LINKS))
            throw new BoltLmmWorkflowData.Unavailable("Provide the separately prepared BOLT executable and BUILD.json; binding never downloads or installs");
        var metadata=build(json(record,8_388_608));
        var value=new LinkedHashMap<String,Object>(); value.put("schema_version",1);value.put("profile",PROFILE);value.put("system","Linux");value.put("edition",metadata.get("edition"));
        value.put("runtime_root",runtime.getParent().toString());value.put("resources",resourcePins());value.put("build",metadata);
        value.put("scope","Exact saved original-control executable/source/compiler/library identities; no build-authenticity, host/CPU, author-recipe or biological-calibration claim.");
        if(!runtime.getFileName().toString().equals("bolt")) throw new IOException("Keep the original runtime filename bolt and its complete declared runtime root");
        Path candidate=out.resolve("runtime-binding-candidate.json");writeJson(candidate,value);var context=new Context(candidate);
        BoltLmmWorkflowData.copy(record,out.resolve("runtime-build.json"),8_388_608);
        Files.createDirectory(out.resolve("worker"));var process=new LinkedHashMap<String,Object>();int exit;
        Map<String,Object> limits=Map.of("limits",Map.of("maximum_member_bytes",16_777_216L,"maximum_output_bytes",33_554_432L,"maximum_files",1000,"timeout_seconds",60));
        try { exit=execute(runtime,List.of(runtime.toString(),"--helpFull"),out,1,limits,process,context::quick); }
        finally { writeJson(out.resolve("PROCESS.json"),process); }
        String stdout=utf8(bytes(out.resolve("worker/stdout.log"),16_777_216));String stderr=utf8(bytes(out.resolve("worker/stderr.log"),16_777_216));
        if(exit==132 || stderr.contains("error while loading shared libraries")) throw new BoltLmmWorkflowData.Unavailable("BOLT CPU/loader prerequisite is unavailable; inspect original traces and select a compatible permitted host");
        if(exit!=0) throw new IOException("Original BOLT binding help probe failed, exit="+exit+"; inspect both traces; no provider fallback");
        if(!banner(stdout+stderr,context.edition) || !(stdout+stderr).contains("--lmmForceNonInf")) throw new IOException("Actual original BOLT edition/options differ");
        context.full();Files.move(candidate,out.resolve("runtime-binding.json"),StandardCopyOption.ATOMIC_MOVE);
    }
}
