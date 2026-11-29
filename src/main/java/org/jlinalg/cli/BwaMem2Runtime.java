/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact complete unmodified official release artifacts. A legacy version banner never selects a release. */
final class BwaMem2Runtime {
    private BwaMem2Runtime() { }
    static final String RESOURCE="/org/jlinalg/omics/bwa-mem2/PROFILES.json";
    static final Pin PROFILE=new Pin(8621,"6b78804a3f874e14fb8b695226934afba38030545c0fecd242e3e356dd7b90c7");
    record Payload(Pin pin,int mode) { }
    record Version(String release,String sourceCommit,String banner,String warning,Map<String,Payload> files) {Version{files=Map.copyOf(files);}}
    record Binding(Path root,Version version,Map<String,Identity> identities) {
        Binding {identities=Map.copyOf(identities);}
        Path binary(){return root.resolve("bwa-mem2");}
        void verify(Runnable cancellation)throws IOException {var current=bind(root,version.release(),cancellation);if(!identities.equals(current.identities()))throw new IOException("Original complete BWA-MEM2 payload identity/mode/state changed during analysis");}
        Map<String,Object> report(){var files=new TreeMap<String,Object>();identities.forEach((name,value)->files.put(name,Map.of("bytes",value.pin().bytes(),"sha256",value.pin().sha256(),"mode",value.mode())));var result=new LinkedHashMap<String,Object>();result.put("root",root.toString());result.put("selected_original_release",version.release());result.put("original_source_commit",version.sourceCommit());result.put("expected_literal_program_and_SAM_version",version.banner());result.put("profile",PROFILE);result.put("entire_original_payload",files);result.put("original_version_metadata_warning",version.warning());result.put("hashes_authenticate_provenance",false);return result;}
    }
    static Map<?,?> profiles()throws IOException {
        byte[] bytes;try(var stream=BwaMem2Runtime.class.getResourceAsStream(RESOURCE)){if(stream==null)throw new IOException("Packaged original BWA-MEM2 identities unavailable");bytes=stream.readNBytes(1048577);if(bytes.length>1048576)throw new IOException("Packaged BWA-MEM2 metadata exceeds capacity");}
        if(!new Pin(bytes.length,sha(bytes)).equals(PROFILE))throw new IOException("Packaged complete original BWA-MEM2 identity profile changed");
        var root=object(NextflowParameters.parse(utf8(bytes),1048576,100000));if(integer(root.get("schema_version"),1,1)!=1||!"BWA-MEM2".equals(root.get("engine"))||!"Linux x86_64".equals(root.get("platform")))throw new IOException("Original BWA-MEM2 profile schema/platform differs");return root;
    }
    static Version version(String release)throws IOException {
        var versions=object(profiles().get("versions"));if(!versions.containsKey(release))throw new NextflowProcess.Unavailable("Exact original BWA-MEM2 release unavailable: "+release+". Supply supported2.2.1 or2.3 separately or skip dependent alignment; no version substitution.");
        var row=object(versions.get(release));if(!release.equals(row.get("original_release")))throw new IOException("Original release profile key differs");var files=new TreeMap<String,Payload>();
        for(var entry:object(row.get("original_runtime_files")).entrySet()){String name=member(text(entry.getKey()));if(name.contains("/"))throw new IOException("Original BWA-MEM2 runtime member is not flat");var p=object(entry.getValue());files.put(name,new Payload(fingerprint(p,100000000), (int)integer(p.get("mode"),0,0777)));}
        if(files.size()!=10||!files.keySet().containsAll(Set.of("bwa-mem2","bwa-mem2.avx","bwa-mem2.avx2","bwa-mem2.avx512bw","bwa-mem2.sse41","bwa-mem2.sse42","LICENSE","NEWS.md","README.md","README-ori.md")))throw new IOException("Incomplete whole original dispatcher/SIMD/runtime profile");
        return new Version(release,text(row.get("original_source_commit")),text(row.get("expected_literal_original_version_banner")),row.get("warning")==null?null:text(row.get("warning")),files);
    }
    static void linux()throws IOException {if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Original BWA-MEM2 source execution requires permitted Linux x86_64 Java. Use a permitted native Linux/WSL runtime, or skip dependent alignment. Native saved-evidence verification is separate.");}
    static Binding bind(Path root,String release,Runnable cancellation)throws IOException {
        linux();Version version=version(release);
        if(!Files.exists(root,LinkOption.NOFOLLOW_LINKS)||!Files.isReadable(root))throw new NextflowProcess.Unavailable("Missing/forbidden complete original BWA-MEM2 runtime: "+root+". Extract the exact official release separately where permitted; otherwise skip alignment.");
        directory(root);var members=new TreeSet<String>();try(var stream=Files.list(root)){for(Path file:stream.toList())members.add(file.getFileName().toString());}
        var missing=new TreeSet<>(version.files().keySet());missing.removeAll(members);if(!missing.isEmpty())throw new NextflowProcess.Unavailable("Incomplete original BWA-MEM2 artifact; missing "+missing+". Supply every original release file, including the dispatcher, all SIMD binaries and notices, in a separate permitted prefix. Dependent alignment skipped.");
        if(!members.equals(version.files().keySet()))throw new IOException("Unexpected original BWA-MEM2 runtime members; preserve the existing installation and use a separately prepared complete exact official prefix");
        var identities=new TreeMap<String,Identity>();for(String name:members){cancellation.run();Path file=root.resolve(name);if(!Files.isReadable(file))throw new NextflowProcess.Unavailable("Original runtime payload is unreadable/forbidden: "+name+". Supply permitted setup separately or skip alignment.");identities.put(name,identity(file,100000000,cancellation));}
        boolean selected=matches(version,identities);
        if(!selected){
            for(String other:Set.of("2.2.1","2.3"))if(!other.equals(release)&&matches(version(other),identities))throw new NextflowProcess.Unavailable("Installed complete original artifact is"+other+", requested"+release+". Both report the legacy2.2.1 banner; supply the exact requested release separately or skip alignment, without substitution.");
            throw new IOException("Original BWA-MEM2 complete payload SHA256/length differs from the selected official release; preserve it and restore exact permitted setup in a NEW prefix");
        }
        for(var entry:identities.entrySet())if(entry.getValue().mode()!=version.files().get(entry.getKey()).mode())throw new NextflowProcess.Unavailable("Original BWA-MEM2 permission modes are unavailable/different. Prepare the unchanged full archive on a permitted native Linux filesystem that retains its original modes; skip dependent alignment until then. Do not patch binaries or omit files.");
        for(String name:members)if(name.startsWith("bwa-mem2")&&!Files.isExecutable(root.resolve(name)))throw new NextflowProcess.Unavailable("Original BWA-MEM2 executable is forbidden: "+name+". Complete permitted setup separately or skip alignment.");
        return new Binding(root,version,identities);
    }
    private static boolean matches(Version version,Map<String,Identity> actual){return actual.keySet().equals(version.files().keySet())&&actual.entrySet().stream().allMatch(e->e.getValue().pin().equals(version.files().get(e.getKey()).pin()));}
    static void banner(Path captured,Version version)throws IOException {byte[] raw=bytes(captured,4096);if(!utf8(raw).equals(version.banner()+"\n"))throw new IOException("Original BWA-MEM2 literal version output differs from its exact pinned artifact/source profile; no banner repaired or inferred release accepted");}
}
