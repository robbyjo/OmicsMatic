/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Full bound private payload and host libraries, checked before and after use. */
final class MungeSumstatsRuntime {
    private MungeSumstatsRuntime(){ }
    static final String RESOURCE="/org/jlinalg/omics/mungesumstats/";
    static byte[] resource(String name)throws IOException {try(var in=MungeSumstatsRuntime.class.getResourceAsStream(RESOURCE+name)){if(in==null)throw new IOException("Missing packaged MungeSumstats asset "+name);byte[] b=in.readNBytes(8_388_609);if(b.length>8_388_608)throw new IOException("MungeSumstats resource capacity");return b;}}
    static Pin asset(String name)throws IOException {byte[] b=resource(name);return new Pin(b.length,sha(b));}
    record Bound(Path file,Path home,Path rscript,Pin identity,Map<?,?> declaration) {
        void verify(Runnable check)throws IOException {if(!pin(file,67_108_864,check).equals(identity))throw new IOException("MungeSumstats runtime binding changed");verifyPayload(declaration,check);}
    }
    static Bound open(Path file,String edition,Runnable check)throws IOException {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Original MungeSumstats CPU execution requires qualified Linux x86_64; saved native verification supports Windows");
        if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing permitted exact MungeSumstats runtime binding; export setup and prepare/bind it, or skip dependent analysis");
        Pin identity=pin(file,67_108_864,check);var d=object(json(file,67_108_864));verifyDeclaration(d,edition);
        Path home=directory(MungeSumstatsRequest.path(d.get("runtime_home"))),rscript=MungeSumstatsRequest.path(d.get("rscript"));if(!rscript.toRealPath().startsWith(home)||!Files.isExecutable(rscript))throw new NextflowProcess.Unavailable("Missing permitted contained MungeSumstats Rscript");
        Path probe=file.getParent().resolve("probe.json");if(!pin(probe,4_194_304,check).equals(fingerprint(d.get("probe"),4_194_304)))throw new IOException("MungeSumstats import evidence changed");
        var health=object(json(probe,4_194_304));if(!edition.equals(health.get("edition"))||!Boolean.TRUE.equals(health.get("original_payload_unchanged")))throw new IOException("Original source health evidence incomplete");
        var b=new Bound(file,home,rscript,identity,d);b.verify(check);return b;
    }
    static void verifyDeclaration(Map<?,?> d,String edition)throws IOException {
        keys(d,"kind","edition","rscript","runtime_home","profile","binder","probe","runtime_files","host_files","installation_performed","old_reports_refreshed","probe_assets");
        if(!"BOUND_ORIGINAL_MUNGESUMSTATSR_R_WORKFLOW".equals(d.get("kind"))||!edition.equals(d.get("edition"))||!Boolean.FALSE.equals(d.get("installation_performed"))||!Boolean.FALSE.equals(d.get("old_reports_refreshed")))throw new NextflowProcess.Unavailable("Unqualified original MungeSumstats runtime binding");
        for(String name:List.of("probe.R","original_guard.R","CHAIN-SOURCE.json"))if(!asset(name).equals(fingerprint(object(d.get("probe_assets")).get(name),8_388_608)))throw new IOException("MungeSumstats original import verifier differs: "+name);
        if(!asset("LOCK.json").equals(fingerprint(d.get("profile"),8_388_608))||!asset("bind_runtime.py").equals(fingerprint(d.get("binder"),8_388_608)))throw new IOException("MungeSumstats source profile or binding code differs; retain previous evidence and create a separately diagnosed NEW binding");
    }
    static void verifyPayload(Map<?,?> d,Runnable check)throws IOException {
        Path root=directory(MungeSumstatsRequest.path(d.get("runtime_home")));var rows=object(d.get("runtime_files"));var found=new HashSet<String>();int count=0;
        try(var walk=Files.walk(root)){var it=walk.iterator();while(it.hasNext()){
            check.run();Path p=it.next();if(p.equals(root))continue;if(++count>200_000)throw new IOException("MungeSumstats complete runtime population capacity");String n=member(root.relativize(p).toString());
            var row=object(rows.get(n));String kind=text(row.get("kind"));
            if(Files.isSymbolicLink(p)){keys(row,"kind","target");if(!kind.equals("symlink")||!Files.readSymbolicLink(p).toString().equals(text(row.get("target")))||!p.toRealPath().startsWith(root))throw new IOException("Original runtime link changed "+n);}
            else if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS)){keys(row,"kind","mode");if(!kind.equals("directory")||mode(p)!=integer(row.get("mode"),0,0777))throw new IOException("Original runtime directory changed "+n);}
            else{keys(row,"kind","mode","bytes","sha256");if(!kind.equals("file")||!pin(p,20_000_000_000L,check).equals(fingerprint(row,20_000_000_000L))||mode(p)!=integer(row.get("mode"),0,0777))throw new IOException("Original runtime file changed "+n);}
            found.add(n);
        }}if(!found.equals(rows.keySet()))throw new IOException("Original complete runtime population differs");
        for(var e:object(d.get("host_files")).entrySet()){Path p=MungeSumstatsRequest.path(e.getKey());var row=object(e.getValue());if(!pin(p,20_000_000_000L,check).equals(fingerprint(row,20_000_000_000L))||mode(p)!=integer(row.get("mode"),0,0777))throw new IOException("Bound MungeSumstats host library changed "+p);}
    }
}
