/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.ZipFile;
import static org.jlinalg.cli.NextflowFiles.*;

/** Independent full original payload and installed-environment admission. */
final class Yap168Runtime {
    private Yap168Runtime() { }
    static final String ROOT="/org/jlinalg/omics/yap168-runtime/";
    static final String PROFILE="YAP_1_6_8_ORIGINAL_EXECUTION_PREREQUISITES_V1";
    static byte[] asset(String name)throws IOException{return resource(ROOT+name);}
    private static byte[] resource(String name)throws IOException {
        try(var input=Yap168Runtime.class.getResourceAsStream(name)){if(input==null)throw new IOException("Missing packaged YAP resource: "+name);return input.readAllBytes();}
    }
    static Map<?,?> profiles()throws IOException{return object(SimpleJson.parse(utf8(asset("PROFILES.json"))));}
    record Bound(Path binding,Pin bindingPin,Path root,Map<?,?> declaration,Map<?,?> inventories,
            Map<Path,Identity> fixed,Map<Path,Path> aliases,Map<Path,Pin> wheelFiles) {
        Bound {fixed=Map.copyOf(fixed);aliases=Map.copyOf(aliases);wheelFiles=Map.copyOf(wheelFiles);}
        Path program(String key)throws IOException{return BismarkRuntime.safe(declaration.get(key));}
        void verify(Runnable check)throws IOException {
            for(var alias:aliases.entrySet())if(!alias.getKey().toRealPath().equals(alias.getValue()))throw new IOException("Admitted host/runtime executable alias changed");
            for(var file:fixed.entrySet())if(!file.getValue().equals(identity(file.getKey(),1000000000,check)))throw new IOException("Admitted YAP runtime binding/host/archive changed: "+file.getKey());
            for(var tree:inventories.entrySet()) {
                var d=object(tree.getValue());verifyTree(BismarkRuntime.safe(d.get("path")),object(d.get("entries")),check);
            }
            for(var file:wheelFiles.entrySet())if(!file.getValue().equals(pin(file.getKey(),1000000000,check)))throw new IOException("Installed original YAP wheel source changed: "+file.getKey());
        }
        Map<String,String> environment(Path output,BismarkRuntime.Bound mapper)throws IOException {
            var env=new TreeMap<>(mapper.environment(output));env.put("PATH",program("samtools").getParent()+":"+program("bedtools").getParent()+":"+mapper.aligner()+":"+mapper.pythonDirectory()+":/usr/bin:/bin");
            env.put("OPENBLAS_NUM_THREADS","1");env.put("MKL_NUM_THREADS","1");env.put("NUMEXPR_NUM_THREADS","1");return Map.copyOf(env);
        }
    }
    static Bound open(Path supplied,Runnable check)throws IOException {
        try{return completed(supplied,check);}catch(NoSuchFileException|AccessDeniedException missing){throw new NextflowProcess.Unavailable("Missing/forbidden YAP prerequisite; skip dependent analysis and prepare exact permitted offline/download runtime separately: "+missing);}
    }
    private static Bound completed(Path supplied,Runnable check)throws IOException {
        BismarkRuntime.requireLinux();
        if(!Files.isRegularFile(supplied,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing YAP prerequisite binding; export/setup original runtimes separately. Analysis never installs or downloads software.");
        Path binding=BismarkRuntime.safe(supplied.toString()),root=directory(binding.getParent());
        if(mode(root)!=0700)throw new IOException("Require private0700 original YAP setup root");
        Path complete=root.resolve("COMPLETED.json"),inventory=root.resolve("INSTALLED-INVENTORY.json");
        if(!Files.isRegularFile(complete,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("YAP prerequisite setup is incomplete; inspect its warnings and use successful separate setup");
        var d=object(json(binding,1048576));var c=object(json(complete,1048576));
        if(!text(c.get("status")).equals("ORIGINAL_YAP168_EXECUTION_PREREQUISITES_READY")||!fingerprint(c.get("binding_pin"),1048576).equals(pin(binding,1048576,check)))throw new IOException("YAP binding is not the exact completed prerequisite setup");
        if(integer(d.get("schema_version"),1,1)!=1||!text(d.get("profile")).equals(PROFILE)||!text(d.get("python_version")).equals("3.8.18"))throw new NextflowProcess.Unavailable("Unsupported original YAP prerequisite profile; no environment/version substitution");
        for(var item:Map.of("profiles_pin",ROOT+"PROFILES.json","yap_profiles_pin","/org/jlinalg/omics/yap168/PROFILES.json","bismark_profiles_pin","/org/jlinalg/omics/bismark/PROFILES.json","installer_pin",ROOT+"prepare_runtime.py").entrySet()) {
            byte[] data=resource(item.getValue());if(!fingerprint(d.get(item.getKey()),1000000).equals(new Pin(data.length,sha(data))))throw new NextflowProcess.Unavailable("Setup used another packaged source/profile; prepare a NEW runtime from the selected JAR, without refreshing saved identities");
        }
        if(!strings(d.get("supported_allcools_commands")).equals(List.of("bam-to-allc","extract-allc")))throw new IOException("YAP requires the exact selected ALLCools command closure");
        if(!fingerprint(d.get("inventory_pin"),20000000).equals(pin(inventory,20000000,check)))throw new IOException("Original installed YAP inventory changed");
        var inventories=object(json(inventory,20000000));var locations=Map.of("cutadapt","cutadapt-venv","methylome","methylome-venv","source","cemba-data","samtools_source","samtools-source","samtools_installed","samtools-1.9","binaries","bin");
        if(!inventories.keySet().equals(locations.keySet()))throw new IOException("Unexpected/missing YAP prerequisite trees");
        for(var item:locations.entrySet()){var row=object(inventories.get(item.getKey()));keys(row,"path","entries");if(!root.resolve(item.getValue()).equals(BismarkRuntime.safe(row.get("path"))))throw new IOException("Installed YAP tree escapes its expected private location");}
        var profiles=profiles();
        for(var item:Map.of("source","cemba-data","picard","picard-3.0.0.jar","cutadapt_python","cutadapt-venv/bin/python","methylome_python","methylome-venv/bin/python","samtools","samtools-1.9/bin/samtools","bgzip","samtools-1.9/bin/bgzip","tabix","samtools-1.9/bin/tabix","bedtools","bin/bedtools").entrySet())if(!root.resolve(item.getValue()).equals(BismarkRuntime.safe(d.get(item.getKey()))))throw new IOException("Selected executable/source differs from the admitted YAP tree");
        var binaries=object(profiles.get("binaries"));
        for(String key:List.of("picard-3.0.0","bedtools-2.30.0")) {
            Path file=root.resolve(key.startsWith("picard")?"picard-3.0.0.jar":"bin/bedtools");
            if(!fingerprint(binaries.get(key),1000000000).equals(pin(file,1000000000,check)))throw new IOException("Original YAP binary differs from the independent packaged release pin: "+key);
        }
        var fixed=new LinkedHashMap<Path,Identity>();var aliases=new LinkedHashMap<Path,Path>();
        for(Path file:List.of(binding,complete,inventory))fixed.put(file,identity(file,20000000,check));
        var executables=object(d.get("executables"));if(executables.size()!=3)throw new IOException("Unexpected YAP host/JAR executable declarations");
        Path java=BismarkRuntime.safe(d.get("java"));boolean foundJava=false,foundPicard=false;Pin hostPython=null;
        for(var e:executables.entrySet()) {
            Path file=BismarkRuntime.safe(e.getKey());Pin expected=fingerprint(e.getValue(),1000000000);
            if(!pin(file,1000000000,check).equals(expected))throw new IOException("Original YAP host/JAR executable changed");
            if(file.equals(java))foundJava=true;else if(file.equals(root.resolve("picard-3.0.0.jar")))foundPicard=true;else {if(!file.getFileName().toString().equals("python3.8"))throw new IOException("Unexpected host interpreter");hostPython=expected;}
            fixed.put(file,identity(file,1000000000,check));
        }
        if(!foundJava||!foundPicard||hostPython==null)throw new IOException("Missing original Java/Picard/CPython identities");
        for(String name:List.of("cutadapt_python","methylome_python")){Path file=BismarkRuntime.safe(d.get(name));if(!pin(file,1000000000,check).equals(hostPython))throw new IOException("Private Python interpreter differs from its original host executable");}
        for(Path alias:List.of(java,root.resolve("samtools-1.9/bin/samtools"),root.resolve("samtools-1.9/bin/bgzip"),root.resolve("samtools-1.9/bin/tabix"),root.resolve("bin/bedtools"),root.resolve("cutadapt-venv/bin/python"),root.resolve("methylome-venv/bin/python"))) {
            if(!Files.isExecutable(alias))throw new NextflowProcess.Unavailable("Original YAP prerequisite executable is unavailable/forbidden: "+alias);aliases.put(alias,alias.toRealPath());
        }
        var yap=object(object(SimpleJson.parse(utf8(resource("/org/jlinalg/omics/yap168/PROFILES.json")))).get("source"));
        verifyTree(root.resolve("cemba-data"),object(yap.get("payload")),check);
        var sam=object(BismarkRuntime.profiles().get("samtools-1.9-source"));verifyTree(root.resolve("samtools-source"),object(sam.get("payload")),check);
        var wheelFiles=new TreeMap<Path,Pin>();
        for(var closure:Map.of("cutadapt_wheels","cutadapt-venv","methylome_wheels","methylome-venv").entrySet()) {
            for(Object item:list(profiles.get(closure.getKey()))) {
                var wheel=object(item);Path archive=root.resolve("downloads").resolve(member(text(wheel.get("filename"))));
                if(!fingerprint(wheel,1000000000).equals(pin(archive,1000000000,check)))throw new IOException("Original whole wheel changed: "+archive);
                fixed.put(archive,identity(archive,1000000000,check));readWheel(archive,root.resolve(closure.getValue()).resolve("lib/python3.8/site-packages"),wheelFiles,check);
            }
        }
        var bound=new Bound(binding,pin(binding,1048576,check),root,d,inventories,fixed,aliases,wheelFiles);bound.verify(check);return bound;
    }
    private static void readWheel(Path archive,Path site,Map<Path,Pin> expected,Runnable check)throws IOException {
        try(var zip=new ZipFile(archive.toFile())) {
            var entries=zip.entries();var names=new HashSet<String>();
            while(entries.hasMoreElements()) {
                check.run();var entry=entries.nextElement();if(entry.isDirectory())continue;String name=member(entry.getName());if(!names.add(name)||name.contains(".data/"))throw new IOException("Unexpected duplicate/relocated wheel payload");
                if(name.endsWith(".dist-info/RECORD"))continue;
                MessageDigest digest;try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}long count=0;
                try(var input=zip.getInputStream(entry)){byte[] buffer=new byte[65536];for(int n;(n=input.read(buffer))>=0;){check.run();count=Math.addExact(count,n);if(count>1000000000)throw new IOException("Original wheel entry exceeds byte capacity");digest.update(buffer,0,n);}}
                Pin value=new Pin(count,HexFormat.of().formatHex(digest.digest()));Path target=site.resolve(name);Pin previous=expected.putIfAbsent(target,value);if(previous!=null&&!previous.equals(value))throw new IOException("Conflicting installed original wheel payloads");
                if(!value.equals(pin(target,1000000000,check)))throw new IOException("Installed original wheel differs from independently pinned archive: "+name);
            }
        }
    }
    private static void verifyTree(Path root,Map<?,?> expected,Runnable check)throws IOException {
        directory(root);if(expected.size()>100000)throw new IOException("YAP runtime inventory exceeds complete capacity");var seen=new HashSet<String>();
        try(var stream=Files.walk(root)) {
            for(Path file:stream.filter(p->!p.equals(root)).toList()) {
                check.run();String name=root.relativize(file).toString().replace('\\','/');Object value=expected.get(name);
                if(value==null){if(Files.isDirectory(file,LinkOption.NOFOLLOW_LINKS)&&expected.keySet().stream().anyMatch(k->k.toString().startsWith(name+"/")))continue;throw new IOException("Unexpected original YAP runtime entry: "+name);}
                var e=object(value);String kind=text(e.get("kind"));
                if(kind.equals("symlink")) {
                    if(!Files.isSymbolicLink(file)||!Files.readSymbolicLink(file).toString().equals(text(e.get("target")))||!file.toRealPath().startsWith(root))throw new IOException("Private YAP runtime link differs or escapes");
                }else {
                    if(Files.isSymbolicLink(file)||mode(file)!=integer(e.get("mode"),0,0777))throw new IOException("Original YAP runtime mode/link changed");
                    if(kind.equals("directory")){if(!Files.isDirectory(file,LinkOption.NOFOLLOW_LINKS))throw new IOException("Original YAP directory differs");}
                    else if(!kind.equals("file")||!pin(file,1000000000,check).equals(fingerprint(e,1000000000)))throw new IOException("Original YAP runtime file differs: "+name);
                }
                seen.add(name);
            }
        }
        if(!seen.equals(expected.keySet()))throw new IOException("Incomplete original YAP runtime population; no prefix admitted");
    }
}
