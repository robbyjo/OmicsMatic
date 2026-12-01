/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** A separately prepared static original executable; analysis never downloads or installs. */
final class ClusterBusterRuntime {
    private ClusterBusterRuntime() { }
    static final String PROFILE="CLUSTER_BUSTER_06FEE8B_GNU_STATIC_X64_V1";
    static final String COMMIT="06fee8b987dec6c1202073fa4f6532016138b635";
    static final List<String> RESOURCES=List.of("source-lock.json","prepare_runtime.py");
    static byte[] resource(String name)throws IOException {
        try(var input=ClusterBusterRuntime.class.getResourceAsStream("/org/jlinalg/omics/clusterbuster/"+name)){
            if(input==null)throw new IOException("Missing owned Cluster-Buster preparation resource: "+name);byte[] raw=input.readNBytes(1_048_577);
            if(raw.length>1_048_576)throw new IOException("Preparation resource capacity exceeded");return raw;
        }
    }
    static void export(Path target)throws IOException {for(String name:RESOURCES)Files.write(target.resolve(name),resource(name),StandardOpenOption.CREATE_NEW);}
    static Pin sourceLock()throws IOException {byte[] raw=resource("source-lock.json");return new Pin(raw.length,sha(raw));}
    static String system()throws IOException {
        String os=System.getProperty("os.name","").toLowerCase(Locale.ROOT);
        if(os.startsWith("windows"))return "Windows";if(os.equals("linux"))return "Linux";
        throw new ClusterBusterData.Unavailable("The explicit original Cluster-Buster runtime profile supports native Windows or Linux; do not enable local WSL");
    }
    static Map<?,?> build(Object raw)throws IOException {
        var value=object(raw);
        if(!PROFILE.equals(value.get("profile"))||!COMMIT.equals(value.get("source_commit"))||!"UNMODIFIED_PRIVATE_CLUSTERBUSTER_SOURCE_BUILD".equals(value.get("status")))throw new ClusterBusterData.Unavailable("Unsupported source build; separately prepare the exact permitted original scanner profile");
        if(!Boolean.FALSE.equals(value.get("source_patched"))||!Boolean.FALSE.equals(value.get("algorithm_modified"))||!Boolean.FALSE.equals(value.get("author_build_reproduced"))||!Boolean.FALSE.equals(value.get("analysis_executed")))throw new IOException("Original source build scope changed; no patched source or author-build claim");
        if(!sourceLock().equals(fingerprint(value.get("source_lock"),1_048_576)))throw new IOException("Original source lock differs; no saved binding refresh");
        var lock=object(SimpleJson.parse(utf8(resource("source-lock.json"))));var expected=new TreeMap<String,Object>();
        for(var entry:object(lock.get("files")).entrySet()){
            var row=object(entry.getValue());expected.put(text(entry.getKey()),Map.of("bytes",row.get("bytes"),"sha256",row.get("sha256")));
        }
        same(expected,value.get("source_files"),"Complete original source identities differ");
        String platform=text(value.get("system"));if(!List.of("Windows","Linux").contains(platform))throw new ClusterBusterData.Unavailable("Unsupported original source build platform");
        var flags=new ArrayList<String>(List.of("-Wall","-std=c++0x","-O3","-march=x86-64","-DNDEBUG","-static"));if(platform.equals("Windows"))flags.add("-Wl,--no-insert-timestamp");flags.add("-DGIT_COMMIT_INFO=\""+text(lock.get("version_macro"))+"\"");
        same(flags,value.get("compiler_flags"),"Original source build flags differ; no numerical compiler-profile substitution");
        if(!text(value.get("version_stdout")).strip().equals("CLUSTER-BUSTER:  "+text(lock.get("version_macro"))))throw new IOException("Source build version declaration differs");
        fingerprint(value.get("binary"),268_435_456);return value;
    }
    static Map<String,String> environment(Path executable){
        var env=new HashMap<String,String>();var paths=new ArrayList<String>();paths.add(executable.getParent().toString());
        for(String name:List.of("SystemRoot","WINDIR"))if(System.getenv(name)!=null)env.put(name,System.getenv(name));
        if(System.getenv("SystemRoot")!=null)paths.add(Path.of(System.getenv("SystemRoot"),"System32").toString());else paths.add("/usr/bin");
        env.put("PATH",String.join(System.getProperty("path.separator"),paths));env.put("LANG","C");env.put("LC_ALL","C");env.put("TZ","UTC");return env;
    }
    static int execute(Path executable,List<String> command,Path root,Map<String,Object> limits,Map<String,Object> manifest,ScenicWorkflowProcess.Check check)throws Exception {
        try{return ScenicWorkflowProcess.execute(command,environment(executable),root,limits,manifest,check);}
        catch(ScenicWorkflowContracts.Unavailable error){throw new ClusterBusterData.Unavailable("Declared original Cluster-Buster executable cannot start or execution is forbidden; skip dependent assessment",error);}
        catch(IOException error){throw new IOException(error.getMessage().replace("SCENIC","Cluster-Buster").replace("Declared Python","Declared Cluster-Buster executable"),error);}
    }
    static void bind(Path executable,Path record,Path root)throws Exception {
        executable=ClusterBusterData.path(executable.toAbsolutePath().normalize().toString());record=record.toAbsolutePath().normalize();
        if(!Files.isRegularFile(executable,LinkOption.NOFOLLOW_LINKS)||!Files.isExecutable(executable)||!Files.isRegularFile(record,LinkOption.NOFOLLOW_LINKS))throw new ClusterBusterData.Unavailable("Separately prepare a permitted original executable and BUILD.json; installation is not performed during binding or analysis");
        var metadata=build(json(record,4_194_304));if(!system().equals(metadata.get("system")))throw new ClusterBusterData.Unavailable("The declared source build belongs to another operating system");
        Pin binary=pin(executable,268_435_456,()->{});if(!binary.equals(fingerprint(metadata.get("binary"),268_435_456)))throw new IOException("Original executable differs from its immutable source build record");
        ClusterBusterData.copy(record,root.resolve("runtime-build.json"),4_194_304);Files.createDirectory(root.resolve("worker"));
        var limits=Map.<String,Object>of("limits",Map.of("maximum_member_bytes",33_554_432L,"maximum_output_bytes",67_108_864L,"maximum_files",1000,"timeout_seconds",30));var process=new LinkedHashMap<String,Object>();int exit;
        Path fixed=executable;try{exit=execute(executable,List.of(executable.toString(),"-V"),root,limits,process,()->{if(!pin(fixed,268_435_456,()->{}).equals(binary))throw new IOException("Original executable changed during binding");});}
        finally{writeJson(root.resolve("PROCESS.json"),process);}
        if(exit!=0)throw new IOException("Original version probe failed; inspect worker/stderr.log");
        String actual=utf8(bytes(root.resolve("worker/stdout.log"),1_048_576));if(!actual.equals(text(metadata.get("version_stdout"))))throw new IOException("Actual original executable version differs from source build record");
        if(!pin(executable,268_435_456,()->{}).equals(binary))throw new IOException("Original executable changed during binding");
        writeJson(root.resolve("runtime-binding.json"),Map.of("schema_version",1,"profile",PROFILE,"executable",executable.toString(),"binary",binary,"system",system(),"source_lock",sourceLock(),"build",metadata,
            "binding_scope","Declared executable and source-build metadata integrity. Host OS/CPU/shared system libraries and source-build authenticity are outside this fingerprint."));
    }
    static Map<?,?> binding(Path file,boolean live)throws IOException {
        var value=object(json(file,8_388_608));keys(value,"schema_version","profile","executable","binary","system","source_lock","build","binding_scope");integer(value.get("schema_version"),1,1);
        if(!PROFILE.equals(value.get("profile")))throw new ClusterBusterData.Unavailable("Unsupported Cluster-Buster source binding");
        var source=build(value.get("build"));same(source.get("binary"),value.get("binary"),"Executable build/binding identity differs");
        if(!source.get("system").equals(value.get("system"))||!sourceLock().equals(fingerprint(value.get("source_lock"),1_048_576)))throw new IOException("Saved original source platform/lock differs");
        if(live&&!system().equals(value.get("system")))throw new ClusterBusterData.Unavailable("Original source binding belongs to another platform; native verification remains portable but fresh original execution requires its declared platform");
        return value;
    }
    static final class Context {
        final Path executable;final String system;final Pin binary;private long checked;private final String stamp;
        Context(Path file)throws IOException {
            if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new ClusterBusterData.Unavailable("Original runtime binding is missing; separately prepare and bind the permitted scanner");
            var value=binding(file,true);executable=ClusterBusterData.path(value.get("executable"));system=text(value.get("system"));binary=fingerprint(value.get("binary"),268_435_456);
            if(!Files.isRegularFile(executable,LinkOption.NOFOLLOW_LINKS)||!Files.isExecutable(executable))throw new ClusterBusterData.Unavailable("Bound original executable is missing or forbidden; restore it exactly or create a separate permitted new binding");
            full();stamp=stamp(executable);
        }
        void full()throws IOException {if(!pin(executable,268_435_456,()->{}).equals(binary))throw new IOException("Bound original Cluster-Buster executable changed; no saved binding refresh");}
        void quick()throws IOException {if(System.nanoTime()-checked>1_000_000_000L){checked=System.nanoTime();if(!stamp.equals(stamp(executable)))throw new IOException("Bound original executable changed during execution");}}
    }
    private static String stamp(Path file)throws IOException {var a=Files.readAttributes(file,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);return a.size()+"/"+a.lastModifiedTime()+"/"+a.fileKey();}
    static void same(Object expected,Object actual,String error)throws IOException {if(!NextflowJson.json(expected).equals(NextflowJson.json(actual)))throw new IOException(error);}
}
