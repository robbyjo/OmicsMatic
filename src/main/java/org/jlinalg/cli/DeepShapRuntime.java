/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Separate original-runtime binding and owned cross-platform source execution. */
final class DeepShapRuntime {
    private DeepShapRuntime() { }
    static final String PROFILE="AVANTI_GENOMIC_SHAP_29D2FF_TF114_NUMPY116_V1";
    static final List<String> RESOURCES=List.of("workflow.py","reference-requirements.txt","fork-source-lock.json","LICENSE-shap.txt","LICENSE-deeplift.txt");
    static Map<String,Pin> resources(Path target)throws IOException {
        var result=new TreeMap<String,Pin>();
        for(String name:RESOURCES)try(var input=DeepShapRuntime.class.getResourceAsStream("/org/jlinalg/omics/deepshap/"+name)){
            if(input==null)throw new IOException("Missing owned original Deep SHAP preparation resource: "+name);
            byte[] raw=input.readNBytes(1_048_577);if(raw.length>1_048_576)throw new IOException("Deep SHAP preparation source exceeds capacity");Files.write(target.resolve(name),raw,StandardOpenOption.CREATE_NEW);result.put(name,new Pin(raw.length,sha(raw)));
        }return result;
    }
    static Map<String,String> environment(Path python,Path worker)throws IOException {
        var result=new HashMap<String,String>();String separator=System.getProperty("path.separator");var path=new ArrayList<String>();path.add(python.getParent().toString());path.add(python.getParent().resolve("DLLs").toString());
        for(String name:List.of("SystemRoot","WINDIR"))if(System.getenv(name)!=null)result.put(name,System.getenv(name));
        if(System.getenv("SystemRoot")!=null)path.add(Path.of(System.getenv("SystemRoot"),"System32").toString());else path.add("/usr/bin");
        if(System.getenv("SystemRoot")==null){Path prefix=python.getParent().getFileName().toString().equals("bin")?python.getParent().getParent():python.getParent();result.put("LD_LIBRARY_PATH",prefix.resolve("lib")+separator+prefix.resolve("lib64"));}
        result.put("PATH",String.join(separator,path));result.put("LANG","C");result.put("LC_ALL","C");result.put("PYTHONNOUSERSITE","1");result.put("PYTHONDONTWRITEBYTECODE","1");
        for(String name:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"))result.put(name,"1");
        result.put("CUDA_VISIBLE_DEVICES","-1");result.put("KERAS_BACKEND","tensorflow");
        for(String name:List.of("home","tmp","matplotlib","keras","ipython"))Files.createDirectories(worker.resolve("cache/"+name));
        for(String name:List.of("HOME","USERPROFILE"))result.put(name,worker.resolve("cache/home").toString());for(String name:List.of("TEMP","TMP","TMPDIR"))result.put(name,worker.resolve("cache/tmp").toString());
        result.put("MPLCONFIGDIR",worker.resolve("cache/matplotlib").toString());result.put("KERAS_HOME",worker.resolve("cache/keras").toString());result.put("IPYTHONDIR",worker.resolve("cache/ipython").toString());return result;
    }
    static Map<String,Object> tree(Path root)throws IOException {
        directory(root);var result=new TreeMap<String,Object>();
        try(var paths=Files.walk(root)) {
            var iterator=paths.iterator();long total=0;int count=0;
            while(iterator.hasNext()) {
                Path path=iterator.next();String relative=root.relativize(path).toString().replace('\\','/');if(relative.isEmpty())continue;
                if(relative.contains("/__pycache__/")||relative.endsWith(".pyc")||relative.endsWith(".pyo"))continue;
                if(Files.isSymbolicLink(path)) {Path target=path.getParent().resolve(Files.readSymbolicLink(path)).normalize();if(!target.startsWith(root))throw new DeepShapData.Unavailable("Runtime source link leaves its explicitly bound prefix: "+path);result.put(relative,Map.of("kind","link","target",root.relativize(target).toString().replace('\\','/')));}
                else if(Files.isDirectory(path,LinkOption.NOFOLLOW_LINKS))continue;
                else {
                    Pin value=pin(path,8_589_934_592L,()->{});total=Math.addExact(total,value.bytes());if(total>137_438_953_472L||++count>100000)throw new IOException("Complete private runtime inventory exceeds supported binding capacity");
                    result.put(relative,Map.of("kind","file","pin",value));
                }
            }
        }return result;
    }
    static int execute(Path python,Path root,String mode,Path request,Map<String,Object> bounds,Map<String,Object> process,ScenicWorkflowProcess.Check check)throws Exception {
        if(!Files.isRegularFile(python)||!Files.isExecutable(python))throw new DeepShapData.Unavailable("Declared permitted Python runtime is absent or not executable: "+python);
        try{return ScenicWorkflowProcess.execute(List.of(python.toString(),"-I","-B",root.resolve("worker/workflow.py").toString(),mode,request.toString()),environment(python,root.resolve("worker")),root,bounds,process,check);}
        catch(ScenicWorkflowContracts.Unavailable missing){throw new DeepShapData.Unavailable("Original genomic Deep SHAP interpreter could not start; supply or separately install the permitted runtime",missing);}
        catch(IOException failure){throw new IOException(failure.getMessage().replace("SCENIC","genomic Deep SHAP"),failure);}
    }
    static void bind(Path python,Path fork,Path root)throws Exception {
        python=python.toAbsolutePath().normalize();fork=fork.toAbsolutePath().normalize();
        if(!Files.isRegularFile(python)||!Files.isDirectory(fork))throw new DeepShapData.Unavailable("Separate binding requires the exact existing Python interpreter and original genomic fork source directory");
        if(!python.toRealPath().equals(python))throw new IOException("Bind the canonical interpreter path, resolving launcher aliases explicitly");
        Path prefix=python.getParent().getFileName().toString().equals("bin")?python.getParent().getParent():python.getParent();
        var beforePrefix=tree(prefix);var beforeFork=tree(fork);Files.createDirectory(root.resolve("worker"));resources(root.resolve("worker"));
        var probe=Map.of("fork_root",fork.toString(),"out",root.resolve("runtime-probe.json").toString());writeJson(root.resolve("probe-request.json"),probe);
        var process=new LinkedHashMap<String,Object>();int exit;
        try{exit=execute(python,root,"probe",root.resolve("probe-request.json"),Map.of("limits",Map.of("maximum_member_bytes",16_777_216L,"maximum_output_bytes",134_217_728L,"maximum_files",10000,"timeout_seconds",180)),process,()->{});}
        finally{writeJson(root.resolve("PROCESS.json"),process);}
        if(exit==3)throw new DeepShapData.Unavailable("Original runtime prerequisites do not satisfy the explicit profile; read worker/stderr.log and separately install the pinned requirements");if(exit!=0)throw new IOException("Original runtime probe failed; read worker/stderr.log, exit "+exit);
        var actual=object(json(root.resolve("runtime-probe.json"),4_194_304));
        if(!DeepShapData.path(actual.get("prefix")).equals(prefix)||!DeepShapData.path(actual.get("base_prefix")).equals(prefix))throw new DeepShapData.Unavailable("Bind a complete standalone Python prefix; a venv with an unbound external base runtime is outside this profile");
        same(beforePrefix,tree(prefix),"Original Python prefix changed during source probe");same(beforeFork,tree(fork),"Original genomic fork changed during source probe");
        writeJson(root.resolve("runtime-binding.json"),Map.of("schema_version",1,"profile",PROFILE,"python",python.toString(),"prefix",prefix.toString(),"fork_root",fork.toString(),"prefix_files",beforePrefix,"fork_files",beforeFork,"probe",actual,"binding_scope","Complete declared prefix and fork files except bytecode; host OS/CPU/shared system libraries and authenticity are outside this fingerprint"));
    }
    static final class Context {
        final Path python,prefix,fork;private final Object prefixFiles,forkFiles;private long checked;private final Map<Path,String> stamps=new HashMap<>();
        Context(Path binding)throws IOException {
            var value=object(json(binding,33_554_432));keys(value,"schema_version","profile","python","prefix","fork_root","prefix_files","fork_files","probe","binding_scope");integer(value.get("schema_version"),1,1);
            if(!PROFILE.equals(value.get("profile")))throw new DeepShapData.Unavailable("Unsupported original genomic Deep SHAP runtime binding; create a NEW binding with the exact permitted profile");
            python=DeepShapData.path(value.get("python"));prefix=DeepShapData.path(value.get("prefix"));fork=DeepShapData.path(value.get("fork_root"));prefixFiles=value.get("prefix_files");forkFiles=value.get("fork_files");
            if(!Files.isRegularFile(python)||!Files.isDirectory(prefix)||!Files.isDirectory(fork))throw new DeepShapData.Unavailable("Bound original genomic runtime is unavailable; restore it exactly or create a separate permitted new binding");
            full();for(Path base:List.of(prefix,fork))try(var files=Files.walk(base)){for(Path path:files.filter(p->Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)&&!p.toString().endsWith(".pyc")&&!p.toString().endsWith(".pyo")).toList())stamps.put(path,stamp(path));}
        }
        void full()throws IOException {same(prefixFiles,tree(prefix),"Bound original Python prefix changed; no saved binding refresh");same(forkFiles,tree(fork),"Bound original genomic fork changed; no provider/source substitution");}
        void quick()throws IOException {
            if(System.nanoTime()-checked<5_000_000_000L)return;checked=System.nanoTime();for(var entry:stamps.entrySet())if(!entry.getValue().equals(stamp(entry.getKey())))throw new IOException("Bound runtime changed during original Deep SHAP: "+entry.getKey());
        }
    }
    private static String stamp(Path file)throws IOException {var a=Files.readAttributes(file,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);return a.size()+"/"+a.lastModifiedTime()+"/"+a.fileKey();}
    static void same(Object expected,Object actual,String message)throws IOException {if(!NextflowJson.json(expected).equals(NextflowJson.json(actual)))throw new IOException(message);}
}
