/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Full original package admission; hashes establish integrity, not execution attestation. */
final class BismarkRuntime {
    private BismarkRuntime() { }
    static final String ROOT="/org/jlinalg/omics/bismark/";
    record Bound(Path binding,Pin bindingPin,Path bismark,Path aligner,Path samtools,Path perl,
            String pythonDirectory,String libraryDirectory,Map<?,?> declaration,Map<String,Path> packages,
            Map<Path,Identity> hostFiles,Map<Path,Path> hostAliases) {
        Bound {packages=Map.copyOf(packages);hostFiles=Map.copyOf(hostFiles);hostAliases=Map.copyOf(hostAliases);}
        void verify(Runnable check)throws IOException {
            if(!pin(binding,1048576,check).equals(bindingPin))throw new IOException("Original Bismark runtime binding changed");
            for(var alias:hostAliases.entrySet())if(!alias.getKey().toRealPath().equals(alias.getValue()))throw new IOException("Selected original host executable alias changed");
            for(var host:hostFiles.entrySet())if(!host.getValue().equals(identity(host.getKey(),1000000000,check)))throw new IOException("Selected host/runtime executable changed");
            verifyPackages(packages,check);
        }
        Map<String,String> environment(Path root) {
            var environment=new TreeMap<String,String>();environment.putAll(Map.of("PATH",aligner+":"+pythonDirectory+":/usr/bin:/bin","HOME",root.resolve("home").toString(),"TMPDIR",root.resolve("workspace").toString(),"LANG","C.UTF-8","LC_ALL","C.UTF-8","TZ","UTC","OMP_NUM_THREADS","1","PYTHONDONTWRITEBYTECODE","1","PYTHONNOUSERSITE","1","PERL_HASH_SEED","0"));
            environment.put("PERL_PERTURB_KEYS","0");if(libraryDirectory!=null)environment.put("LD_LIBRARY_PATH",libraryDirectory);return Map.copyOf(environment);
        }
    }
    static void requireLinux()throws IOException {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Original Bismark execution requires an authorized Linux x86_64 host. Keep local WSL disabled; use exported separate setup where permitted.");
        for(String program:List.of("/usr/bin/setsid","/usr/bin/prlimit","/usr/bin/sort","/usr/bin/gzip","/usr/bin/env"))if(!Files.isExecutable(Path.of(program)))throw new NextflowProcess.Unavailable("Missing/forbidden original Bismark host prerequisite: "+program);
    }
    static Path safe(Object value)throws IOException {
        Path path=BismarkMappingRequest.path(value);if(!path.toString().matches("/[A-Za-z0-9_./-]+")||!path.toRealPath().equals(path))throw new IOException("Legacy upstream shell construction requires canonical ASCII runtime/output paths without spaces or metacharacters");return path;
    }
    static byte[] asset(String name)throws IOException {
        try(var input=BismarkRuntime.class.getResourceAsStream(ROOT+name)){if(input==null)throw new IOException("Missing packaged Bismark asset: "+name);return input.readAllBytes();}
    }
    static Map<?,?> profiles()throws IOException{return object(object(SimpleJson.parse(utf8(asset("PROFILES.json")))).get("packages"));}
    static Bound open(BismarkMappingRequest.Request request,Runnable check)throws IOException {
        return open(request.runtime(),request.bismark(),request.aligner(),check);
    }
    static Bound open(Path binding,String bismark,String aligner,Runnable check)throws IOException {
        try{return openCompleted(binding,bismark,aligner,check);}catch(NoSuchFileException|AccessDeniedException missing){throw new NextflowProcess.Unavailable("Required Bismark runtime/host prerequisite is missing or forbidden. Skip dependent analysis and use permitted separate setup/offline prerequisites: "+missing);}
    }
    private static Bound openCompleted(Path binding,String bismark,String aligner,Runnable check)throws IOException {
        requireLinux();if(!Files.isRegularFile(binding,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing Bismark runtime binding. Export separate setup from this JAR and supply its completed permitted installation; analysis never installs software.");
        binding=safe(binding.toString());if(!Files.isRegularFile(binding.getParent().resolve("COMPLETED.json"),LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Bismark runtime setup is incomplete; use successful separate setup before analysis");var d=object(json(binding,1048576));var complete=object(json(binding.getParent().resolve("COMPLETED.json"),1048576));
        if(!text(complete.get("status")).equals("PINNED_ORIGINAL_RUNTIME_SETUP_COMPLETE")||!fingerprint(complete.get("binding"),1048576).equals(pin(binding,1048576,check)))throw new IOException("Binding is not the exact completed original Bismark setup");
        if(!text(d.get("bismark")).equals(bismark)||!text(d.get("aligner")).equals(aligner))throw new NextflowProcess.Unavailable("Declared exact Bismark/aligner profile differs from runtime setup; no version substitution");
        if(!text(d.get("profiles_sha256")).equals(sha(asset("PROFILES.json"))))throw new NextflowProcess.Unavailable("Runtime was prepared with another profile asset. Export and run setup from the same selected JAR; do not refresh existing bindings.");
        var declarations=object(d.get("packages"));var packages=new TreeMap<String,Path>();var required=new HashSet<>(List.of("bismark-"+bismark,aligner,"samtools-1.9-source"));if(aligner.equals("bowtie2-2.3.0"))required.add("tbb-2020.3");
        var permitted=new HashSet<>(required);permitted.add("bowtie2-2.4.1");
        for(var entry:declarations.entrySet()){String key=text(entry.getKey());if(!permitted.contains(key))throw new IOException("Unexpected runtime package in selected Bismark setup");packages.put(key,safe(entry.getValue()));}
        if(!packages.keySet().containsAll(required))throw new NextflowProcess.Unavailable("Missing complete exact Bismark runtime packages; skip analysis and supply permitted offline prerequisites");
        Path samtools=safe(d.get("samtools"));if(!fingerprint(d.get("samtools_pin"),1000000000).equals(pin(samtools,1000000000,check)))throw new IOException("Original source-built SAMtools1.9 executable changed");
        Path perl=Path.of(text(d.get("perl"))).toRealPath(),pythonDirectory=safe(d.get("python_directory"));String library=null;
        if(aligner.equals("bowtie2-2.3.0")){Path expected=packages.get("tbb-2020.3").resolve("tbb/lib/intel64/gcc4.8");if(!expected.equals(safe(d.get("tbb_library_directory"))))throw new IOException("Legacy TBB load path differs from complete pinned package");library=expected.toString();}else if(d.get("tbb_library_directory")!=null)throw new IOException("Undeclared legacy shared-library load path");
        var hostFiles=new LinkedHashMap<Path,Identity>();var hostAliases=new LinkedHashMap<Path,Path>();
        for(Path alias:List.of(Path.of(text(d.get("perl"))),pythonDirectory.resolve("python"),Path.of("/usr/bin/sort"),Path.of("/usr/bin/gzip"),Path.of("/usr/bin/env"),Path.of("/usr/bin/setsid"),Path.of("/usr/bin/prlimit"),samtools)){
            Path program=alias.toRealPath();hostAliases.put(alias,program);
            if(!Files.isExecutable(program))throw new NextflowProcess.Unavailable("Required Bismark host executable is missing/forbidden: "+program);hostFiles.put(program,identity(program,1000000000,check));
        }
        var bound=new Bound(binding,pin(binding,1048576,check),packages.get("bismark-"+bismark),packages.get(aligner),samtools,perl,pythonDirectory.toString(),library,d,packages,hostFiles,hostAliases);bound.verify(check);return bound;
    }
    static void verifyPackages(Map<String,Path> packages,Runnable check)throws IOException {
        var profiles=profiles();
        for(var item:packages.entrySet()) {
            Path root=directory(item.getValue());var payload=object(object(profiles.get(item.getKey())).get("payload"));var seen=new HashSet<String>();
            try(var files=Files.walk(root)) {
                for(Path file:files.filter(p->!p.equals(root)).toList()) {
                    check.run();String relative=root.relativize(file).toString().replace('\\','/');Object value=payload.get(relative);
                    if(value==null){if(Files.isDirectory(file,LinkOption.NOFOLLOW_LINKS)&&payload.keySet().stream().anyMatch(k->k.toString().startsWith(relative+"/")))continue;throw new IOException("Unexpected original runtime payload: "+relative);}
                    var expected=object(value);String kind=text(expected.get("kind"));
                    if(Files.isSymbolicLink(file)||mode(file)!=integer(expected.get("mode"),0,0777))throw new IOException("Original runtime payload mode/link changed: "+relative);
                    if(kind.equals("directory")){if(!Files.isDirectory(file,LinkOption.NOFOLLOW_LINKS))throw new IOException("Original runtime directory differs");}
                    else if(!kind.equals("file")||!pin(file,1000000000,check).equals(fingerprint(expected,1000000000)))throw new IOException("Original runtime full file bytes/hash differ: "+relative);
                    seen.add(relative);
                }
            }
            if(!seen.equals(payload.keySet()))throw new NextflowProcess.Unavailable("Missing original Bismark runtime package entries: "+item.getKey()+"; skip analysis and use exact permitted setup without refreshing old identities");
        }
    }
}
