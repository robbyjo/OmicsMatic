/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Pattern;
import static org.jlinalg.cli.NextflowFiles.*;

/** Private exact original executable/libraries; no download or installation during analysis. */
final class GctbWorkflowRuntime {
    private GctbWorkflowRuntime() { }
    static final String PROFILE="ORIGINAL_GCTB205BETA_LINUX_X86_64_ELF_V1";
    static final Pin BINARY=new Pin(2535280,"feab142dccf914a992ad832c8111bc74980ee15d8b8861ae17c86023cff2fe7d");
    static final long MAXIMUM_ELF=268_435_456;
    static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message){super(message);}
        Unavailable(String message,Throwable cause){super(message,cause);}
    }
    static void allowedHost()throws Unavailable {
        if(!"Linux".equals(System.getProperty("os.name"))||!List.of("amd64","x86_64").contains(System.getProperty("os.arch")))
            throw new Unavailable("Original GCTB205 execution/binding needs an existing allowed native Linux x86_64 host; saved Java verification remains portable. Keep WSL disabled.");
    }
    static byte[] resource(String name)throws IOException {
        if(!List.of("SOURCE-LOCK.json","README.md").contains(name))throw new IOException("Unknown GCTB preparation resource");
        try(var in=GctbWorkflowRuntime.class.getResourceAsStream("/org/jlinalg/omics/gctb205/"+name)){
            if(in==null)throw new IOException("Packaged GCTB preparation resource missing: "+name);return in.readAllBytes();
        }
    }
    static Pin sourcePin()throws IOException {byte[] raw=resource("SOURCE-LOCK.json");return new Pin(raw.length,sha(raw));}
    static void export(Path out)throws IOException {
        for(String name:List.of("SOURCE-LOCK.json","README.md"))Files.write(out.resolve(name),resource(name),java.nio.file.StandardOpenOption.CREATE_NEW);
    }
    static Pin fingerprint(Object value)throws IOException {
        var object=object(value);keys(object,"bytes","sha256");return new Pin(integer(object.get("bytes"),0,Long.MAX_VALUE),text(object.get("sha256")));
    }
    static void same(Object a,Object b,String message)throws IOException {
        if(!NextflowJson.json(a).equals(NextflowJson.json(b)))throw new IOException(message);
    }
    static Map<String,String> environment(int threads){
        return Map.of("PATH","/usr/bin:/bin","HOME",System.getProperty("user.home"),"LANG","C","LC_ALL","C","TZ","UTC",
            "OMP_NUM_THREADS",Integer.toString(threads),"OPENBLAS_NUM_THREADS","1","MKL_NUM_THREADS","1");
    }
    static Map<String,Object> processLimits(long member,long total,long files,long timeout){
        return Map.of("limits",Map.of("maximum_member_bytes",member,"maximum_output_bytes",total,"maximum_files",files,"timeout_seconds",timeout));
    }
    static int execute(List<String> argv,int threads,Path root,Map<String,Object> limits,Map<String,Object> process,ScenicWorkflowProcess.Check check)throws Exception {
        try{return ScenicWorkflowProcess.execute(argv,environment(threads),root,limits,process,check);}
        catch(ScenicWorkflowContracts.Unavailable error){throw new Unavailable("Declared original GCTB prerequisite could not start or execution is prohibited; dependent analysis skipped",error);}
        catch(IOException error){throw new IOException(error.getMessage().replace("SCENIC","GCTB").replace("Declared Python","Declared GCTB executable"),error);}
    }
    static void bind(Path executable,Path out)throws Exception {
        allowedHost();executable=executable.toAbsolutePath().normalize();
        if(!Files.isRegularFile(executable,LinkOption.NOFOLLOW_LINKS)||!Files.isExecutable(executable))
            throw new Unavailable("Prepare the permitted original GCTB205 Linux executable separately; binding never installs software");
        if(!BINARY.equals(pin(executable,MAXIMUM_ELF,()->{})))throw new Unavailable("Executable is outside the selected original GCTB205 provider; no automatic edition/build fallback");
        if(!Files.isExecutable(Path.of("/usr/bin/ldd")))throw new Unavailable("Existing permitted ldd is required to bind complete original shared-library dependencies");
        Files.createDirectory(out.resolve("worker"));var process=new LinkedHashMap<String,Object>();int exit;
        Path fixed=executable;
        try{exit=execute(List.of("/usr/bin/ldd",executable.toString()),1,out,processLimits(1_048_576,8_388_608,100,30),process,
                ()->{if(!BINARY.equals(pin(fixed,MAXIMUM_ELF,()->{})))throw new IOException("Original executable changed during dependency binding");});}
        finally{writeJson(out.resolve("PROCESS.json"),process);}
        if(exit!=0)throw new Unavailable("Original ELF dependency probe failed; read worker/stderr.log and use a permitted complete provider");
        String stdout=utf8(bytes(out.resolve("worker/stdout.log"),1_048_576)),stderr=utf8(bytes(out.resolve("worker/stderr.log"),1_048_576));
        if(stdout.contains("not found")||!stderr.isBlank())throw new Unavailable("Original GCTB shared-library prerequisites are missing or forbidden; preserve the probe diagnostics");
        var pattern=Pattern.compile("^\\s*(?:\\S+\\s+=>\\s+)?(/\\S+)\\s+\\(0x[0-9a-fA-F]+\\)\\s*$");
        var libraries=new TreeMap<String,Object>();
        for(String line:stdout.split("\\R")){
            var match=pattern.matcher(line);
            if(match.matches()){
                Path logical=Path.of(match.group(1)),actual=logical.toRealPath();
                libraries.put(logical.toString(),Map.of("path",actual.toString(),"pin",pin(actual,MAXIMUM_ELF,()->{})));
            }else if(!line.isBlank()&&!line.stripLeading().startsWith("linux-vdso.so.1 "))throw new IOException("Unrecognized original dependency-probe line: "+line);
        }
        if(libraries.isEmpty())throw new IOException("No complete original shared-library inventory captured");
        var binding=Map.of("schema_version",1,"profile",PROFILE,"executable",executable.toString(),"binary",BINARY,"source_lock",sourcePin(),
            "libraries",libraries,"original_source_patched",false,"runtime_payload_exported",false,
            "scope","Exact executable and ldd-resolved library integrity; CPU/kernel, source-to-binary equivalence, build authenticity and analysis history are not authenticated.");
        writeJson(out.resolve("runtime-binding.json"),binding);new Context(out.resolve("runtime-binding.json")).full();
    }
    static Map<?,?> binding(Path path,boolean live)throws IOException {
        var b=object(json(path,8_388_608));keys(b,"schema_version","profile","executable","binary","source_lock","libraries","original_source_patched","runtime_payload_exported","scope");
        integer(b.get("schema_version"),1,1);
        if(!PROFILE.equals(b.get("profile")))throw new Unavailable("Unsupported original GCTB provider profile; no automatic provider substitution");
        if(!BINARY.equals(fingerprint(b.get("binary")))||!sourcePin().equals(fingerprint(b.get("source_lock")))
            ||!Boolean.FALSE.equals(b.get("original_source_patched"))||!Boolean.FALSE.equals(b.get("runtime_payload_exported")))throw new IOException("Saved original provider/source scope differs");
        if(object(b.get("libraries")).isEmpty())throw new IOException("Complete original shared-library binding required");
        if(live)allowedHost();return b;
    }
    static final class Context {
        final Path executable;final Map<?,?> libraries;private final Map<Path,String> stamps=new LinkedHashMap<>();private long checked;
        Context(Path file)throws IOException {
            if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Original GCTB runtime binding is missing; separately prepare/bind the exact permitted executable");
            var b=binding(file,true);executable=Path.of(text(b.get("executable")));libraries=object(b.get("libraries"));
            if(!Files.isExecutable(executable)||!Files.isRegularFile(executable,LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Bound original executable is missing or execution is forbidden");
            full();stamps.put(executable,stamp(executable));
            for(var row:libraries.entrySet()){
                Path logical=Path.of(text(row.getKey()));stamps.put(logical,stamp(logical));
            }
        }
        void full()throws IOException {
            if(!BINARY.equals(pin(executable,MAXIMUM_ELF,()->{})))throw new IOException("Bound original executable changed; no binding refresh admitted");
            for(var row:libraries.entrySet()){
                var value=object(row.getValue());keys(value,"path","pin");Path logical=Path.of(text(row.getKey())),actual=Path.of(text(value.get("path")));
                if(!logical.toRealPath().equals(actual)||!fingerprint(value.get("pin")).equals(pin(actual,MAXIMUM_ELF,()->{})))throw new IOException("Bound original shared library changed: "+logical);
            }
        }
        void quick()throws IOException {
            if(System.nanoTime()-checked<1_000_000_000L)return;checked=System.nanoTime();
            for(var row:stamps.entrySet())if(!row.getValue().equals(stamp(row.getKey())))throw new IOException("Bound original executable/library changed during analysis: "+row.getKey());
        }
    }
    private static String stamp(Path path)throws IOException {
        Path real=path.toRealPath();var a=Files.readAttributes(real,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
        return real+"/"+a.size()+"/"+a.lastModifiedTime()+"/"+a.fileKey();
    }
    static List<String> constrainedCommand(Context runtime,List<String> arguments,int threads,long memoryBytes)throws IOException {
        allowedHost();
        for(String tool:List.of("/usr/bin/prlimit","/usr/bin/taskset","/usr/bin/nice"))if(!Files.isExecutable(Path.of(tool)))
            throw new Unavailable("Required permitted native process-limit prerequisite missing: "+tool);
        String line=Files.readAllLines(Path.of("/proc/self/status")).stream().filter(s->s.startsWith("Cpus_allowed_list:")).findFirst().orElseThrow(()->new IOException("Cannot read actual Linux CPU affinity"));
        var cpus=new ArrayList<Integer>();
        for(String token:line.substring(line.indexOf(':')+1).strip().split(",")){
            String[] range=token.split("-");int first=Integer.parseInt(range[0]),last=range.length==1?first:Integer.parseInt(range[1]);
            if(first<0||last<first||last-first>65536)throw new IOException("Invalid Linux CPU affinity range");
            for(int i=first;i<=last&&cpus.size()<threads;i++)cpus.add(i);
        }
        if(cpus.size()<threads)throw new Unavailable("Requested complete GCTB CPU capacity is unavailable in the current allowed affinity; do not change the model or truncate inputs");
        var command=new ArrayList<String>(List.of("/usr/bin/prlimit","--as="+memoryBytes,"--","/usr/bin/taskset","-c",
            cpus.stream().map(Object::toString).collect(java.util.stream.Collectors.joining(",")),"/usr/bin/nice","-n","15",runtime.executable.toString()));
        command.addAll(arguments);return List.copyOf(command);
    }
}
