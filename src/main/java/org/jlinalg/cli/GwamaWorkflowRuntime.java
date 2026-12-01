/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact qualified original executable identity and managed owned-worker execution. */
final class GwamaWorkflowRuntime {
    private GwamaWorkflowRuntime() { }
    static final String PROFILE="GWAMA222_UNMODIFIED_GNU_STATIC_X64_V1";
    static final List<String> RESOURCES=List.of("source-lock.json","prepare_reference_runtime.py");
    static byte[] resource(String name)throws IOException {
        try(var in=GwamaWorkflowRuntime.class.getResourceAsStream("/org/jlinalg/omics/gwama-workflow/"+name)){
            if(in==null)throw new IOException("Packaged GWAMA source lock/preparation helper missing");return in.readAllBytes();
        }
    }
    static Map<?,?> lock()throws IOException{return object(SimpleJson.parse(utf8(resource("source-lock.json"))));}
    static Pin lockPin()throws IOException {byte[] raw=resource("source-lock.json");try{return new Pin(raw.length,HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256").digest(raw)));}catch(java.security.NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    static void export(Path out)throws IOException {for(String name:RESOURCES)Files.write(out.resolve(name),resource(name),StandardOpenOption.CREATE_NEW);}
    static String system()throws IOException {
        String os=System.getProperty("os.name",""),arch=System.getProperty("os.arch","");
        if(!Set.of("amd64","x86_64").contains(arch))throw new GwamaWorkflowData.Unavailable("Original GWAMA profile requires native x86_64; native saved verification is portable");
        if(os.startsWith("Windows"))return "Windows";if(os.equals("Linux"))return "Linux";
        throw new GwamaWorkflowData.Unavailable("Original GWAMA execution profile requires native Windows or Linux; no WSL is created or enabled");
    }
    static void same(Object expected,Object actual,String message)throws IOException {if(!NextflowJson.json(expected).equals(NextflowJson.json(actual)))throw new IOException(message);}
    static Map<?,?> build(Object raw,String platform)throws IOException {
        var b=object(raw);var l=lock();var profile=object(object(l.get("qualified_runtime_profiles")).get(platform));
        if(!Set.of("BUILT_UNMODIFIED_OFFICIAL_GWAMA222_ARCHIVE_PRIVATE_WINDOWS_RUNTIME","BUILT_UNMODIFIED_OFFICIAL_GWAMA222_REFERENCE_RUNTIME").contains(b.get("status")))throw new GwamaWorkflowData.Unavailable("Unsupported GWAMA build-record profile; separately prepare the exact permitted source runtime");
        if(!Boolean.FALSE.equals(b.get("original_source_patched"))||!Boolean.FALSE.equals(b.get("historical_gwama21_reproduced"))||!Boolean.FALSE.equals(b.get("analysis_executed"))||!Boolean.FALSE.equals(b.get("qualified")))throw new IOException("Original GWAMA build scope differs; no patched source/historical-runtime claim admitted");
        same(l.get("source_archive"),b.get("source_archive"),"Original GWAMA source archive identity differs");
        same(l.get("source_files"),b.get("complete_source_files"),"Complete33-file original GWAMA source identity differs");
        var z=object(b.get("zlib_bootstrap"));same(l.get("zlib_archive"),Map.of("bytes",z.get("bytes"),"sha256",z.get("sha256")),"Pinned original zlib archive differs");
        if(!profile.get("binary").equals(b.get("binary"))) {
            if(!fingerprint(profile.get("binary"),268_435_456).equals(fingerprint(b.get("binary"),268_435_456)))throw new GwamaWorkflowData.Unavailable("GWAMA executable is outside the qualified static source-build providers; use a separately qualified provider rather than refreshing saved identities");
        }
        if(!fingerprint(profile.get("compiler_executable"),268_435_456).equals(fingerprint(b.get("compiler_executable"),268_435_456))
            ||!profile.get("compiler_version").equals(b.get("compiler_version")))throw new GwamaWorkflowData.Unavailable("Unsupported GWAMA compiler provider; no automatic compiler-profile substitution");
        if(!profile.get("literal_version_stdout").equals(b.get("literal_version_stdout"))||!"2.1".equals(b.get("literal_analysis_log_label"))||!"2.7".equals(b.get("literal_unused_makefile_version")))throw new IOException("Literal original GWAMA version/log/build labels differ");
        var command=list(b.get("command"));int extra=platform.equals("Windows")?1:0;
        if(command.size()!=24+extra)throw new IOException("Original GWAMA compilation recipe differs");
        List<String> names=List.of("main","marker","statistics","study","chisquaredistr","normaldistr","gammaf","igammaf","ap","global","problem","tools","cohort","commandLine","readFile");
        for(int i=0;i<names.size();i++){String file=text(command.get(i+1)).replace('\\','/');if(!file.endsWith('/'+names.get(i)+".cpp"))throw new IOException("Original complete source compilation order differs");}
        for(int i=0;i<4;i++)if(!List.of("-Wno-deprecated","-O3","-march=x86-64","-static").get(i).equals(command.get(16+i)))throw new IOException("Original GWAMA numerical/compiler flags differ");
        if(!text(command.get(20)).startsWith("-I")||!text(command.get(21)).replace('\\','/').endsWith("/libz.a")
            ||extra==1&&!"-Wl,--no-insert-timestamp".equals(command.get(22))||!"-o".equals(command.get(22+extra)))throw new IOException("Original static source linking recipe differs");
        return b;
    }
    static Map<String,String> environment(Path executable){
        var e=new HashMap<String,String>();var path=new ArrayList<String>();path.add(executable.getParent().toString());
        for(String key:List.of("SystemRoot","WINDIR"))if(System.getenv(key)!=null)e.put(key,System.getenv(key));
        if(System.getenv("SystemRoot")!=null)path.add(Path.of(System.getenv("SystemRoot"),"System32").toString());else path.add("/usr/bin");
        e.put("PATH",String.join(System.getProperty("path.separator"),path));e.put("LC_ALL","C");e.put("LANG","C");e.put("TZ","UTC");return e;
    }
    static int execute(Path executable,List<String> args,Path out,Map<String,Object> limits,Map<String,Object> process,ScenicWorkflowProcess.Check check)throws Exception {
        try{return ScenicWorkflowProcess.execute(args,environment(executable),out,limits,process,check);}
        catch(ScenicWorkflowContracts.Unavailable error){throw new GwamaWorkflowData.Unavailable("Original GWAMA executable cannot start or execution is forbidden; skip dependent assessment",error);}
        catch(IOException error){throw new IOException(error.getMessage().replace("SCENIC","GWAMA").replace("Declared Python","Declared GWAMA executable"),error);}
    }
    static void bind(Path executable,Path record,Path out)throws Exception {
        executable=GwamaWorkflowData.path(executable.toAbsolutePath().normalize().toString());record=record.toAbsolutePath().normalize();
        if(!Files.isRegularFile(executable,LinkOption.NOFOLLOW_LINKS)||!Files.isExecutable(executable)||!Files.isRegularFile(record,LinkOption.NOFOLLOW_LINKS))throw new GwamaWorkflowData.Unavailable("Separately prepare the permitted original GWAMA executable and BUILD.json; no installation occurs during binding");
        String platform=system();var metadata=build(json(record,4_194_304),platform);Pin binary=pin(executable,268_435_456,()->{});
        if(!binary.equals(fingerprint(metadata.get("binary"),268_435_456)))throw new IOException("Original GWAMA executable changed from its immutable build record");
        GwamaWorkflowData.copy(record,out.resolve("runtime-build.json"),4_194_304);Files.createDirectory(out.resolve("worker"));var process=new LinkedHashMap<String,Object>();
        Path fixed=executable;Map<String,Object> limits=Map.of("limits",Map.of("maximum_member_bytes",33_554_432L,"maximum_output_bytes",67_108_864L,"maximum_files",1000,"timeout_seconds",30));int exit;
        try{exit=execute(executable,List.of(executable.toString(),"--version"),out,limits,process,()->{if(!binary.equals(pin(fixed,268_435_456,()->{})))throw new IOException("Original GWAMA executable changed during binding");});}
        finally{writeJson(out.resolve("PROCESS.json"),process);}
        if(exit!=0)throw new IOException("Original GWAMA version probe failed; inspect original stderr");
        if(!utf8(bytes(out.resolve("worker/stdout.log"),1_048_576)).equals(metadata.get("literal_version_stdout")))throw new IOException("Actual original GWAMA version probe differs from the source-build record");
        writeJson(out.resolve("runtime-binding.json"),Map.of("schema_version",1,"profile",PROFILE,"system",platform,"executable",executable.toString(),"binary",binary,"source_lock",lockPin(),"build",metadata,
            "scope","Exact qualified executable/source-build metadata integrity. Host OS, CPU, system libraries and source-build authenticity remain outside this fingerprint."));
    }
    static Map<?,?> binding(Path file,boolean live)throws IOException {
        var b=object(json(file,8_388_608));keys(b,"schema_version","profile","system","executable","binary","source_lock","build","scope");integer(b.get("schema_version"),1,1);
        if(!PROFILE.equals(b.get("profile")))throw new GwamaWorkflowData.Unavailable("Unsupported GWAMA runtime binding; no edition/model substitution");
        String platform=text(b.get("system"));if(!Set.of("Windows","Linux").contains(platform))throw new GwamaWorkflowData.Unavailable("Unsupported original GWAMA platform");
        var source=build(b.get("build"),platform);same(source.get("binary"),b.get("binary"),"GWAMA binding/build identity differs");
        if(!lockPin().equals(fingerprint(b.get("source_lock"),1_048_576)))throw new IOException("Saved GWAMA source lock differs");
        if(live&&!platform.equals(system()))throw new GwamaWorkflowData.Unavailable("GWAMA binding belongs to another operating system; native saved verification remains portable");return b;
    }
    static final class Context {
        final Path executable;final String system;final Pin binary;private final String stamp;private long checked;
        Context(Path file)throws IOException {
            if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new GwamaWorkflowData.Unavailable("GWAMA runtime binding missing; prepare the exact permitted runtime and bind it separately");
            var b=binding(file,true);executable=GwamaWorkflowData.path(b.get("executable"));system=text(b.get("system"));binary=fingerprint(b.get("binary"),268_435_456);
            if(!Files.isRegularFile(executable,LinkOption.NOFOLLOW_LINKS)||!Files.isExecutable(executable))throw new GwamaWorkflowData.Unavailable("Bound original GWAMA executable is missing or forbidden");full();stamp=stamp(executable);
        }
        void full()throws IOException {if(!binary.equals(pin(executable,268_435_456,()->{})))throw new IOException("Bound original GWAMA executable changed; no saved binding refresh");}
        void quick()throws IOException {if(System.nanoTime()-checked>1_000_000_000L){checked=System.nanoTime();if(!stamp.equals(stamp(executable)))throw new IOException("Bound original GWAMA executable changed during execution");}}
    }
    private static String stamp(Path path)throws IOException {var a=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);return a.size()+"/"+a.lastModifiedTime()+"/"+a.fileKey();}
}
