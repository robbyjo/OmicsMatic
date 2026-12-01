/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** A separately bound full original scran runtime; never installs during analysis. */
final class ScranRuntime {
    private ScranRuntime() { }
    static final Set<String> EDITIONS=Set.of("1.28.2","1.30.2","1.34.0");
    static final String RESOURCE="/org/jlinalg/omics/scran/";
    static byte[] resource(String name)throws IOException {
        try(var in=ScranRuntime.class.getResourceAsStream(RESOURCE+name)) {
            if(in==null)throw new IOException("Missing packaged scran asset "+name);
            byte[] raw=in.readNBytes(8_388_609);if(raw.length>8_388_608)throw new IOException("scran asset capacity exceeded");return raw;
        }
    }
    static Pin asset(String name)throws IOException {byte[] raw=resource(name);return new Pin(raw.length,sha(raw));}
    static void platform()throws NextflowProcess.Unavailable {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Original scran execution requires a permitted Linux x86_64 runtime; skip dependent analysis on this host. Keep local WSL disabled; portable saved verification needs no R execution.");
    }
    record Bound(Path file,Path home,Path rscript,Pin identity,Map<?,?> declaration) {
        void verify(Runnable check)throws IOException {
            if(!pin(file,67_108_864,check).equals(identity))throw new IOException("scran runtime declaration changed");
            ScDblFinderRuntime.verifyPayload(declaration,check);
        }
    }
    static Bound open(Path file,String edition,Runnable check)throws IOException {
        platform();if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing permitted scran binding; export and separately prepare/bind the exact runtime, or skip dependent analysis");
        Pin original=pin(file,67_108_864,check);var declaration=object(json(file,67_108_864));verifyDeclaration(declaration,edition);
        Path home=directory(ScranRequest.path(declaration.get("runtime_home"))),rscript=ScranRequest.path(declaration.get("rscript"));
        if(!rscript.toRealPath().startsWith(home)||!Files.isExecutable(rscript)||!Files.isExecutable(home.resolve("bin/openssl")))throw new NextflowProcess.Unavailable("Missing permitted contained scran Rscript/OpenSSL prerequisite");
        Path probe=file.getParent().resolve("probe.json");if(!pin(probe,4_194_304,check).equals(fingerprint(declaration.get("probe"),4_194_304)))throw new IOException("scran original import evidence changed");
        var health=object(json(probe,4_194_304));if(!edition.equals(health.get("edition"))||!Boolean.TRUE.equals(health.get("original_payload_unchanged")))throw new IOException("scran original namespace probe incomplete");
        var bound=new Bound(file,home,rscript,original,declaration);bound.verify(check);return bound;
    }
    static void verifyDeclaration(Map<?,?> d,String edition)throws IOException {
        keys(d,"kind","edition","rscript","runtime_home","profile","binder","probe","runtime_files","host_files","installation_performed","old_reports_refreshed","probe_assets");
        if(!"BOUND_ORIGINAL_SCRAN_R_WORKFLOW".equals(d.get("kind"))||!EDITIONS.contains(edition)||!edition.equals(d.get("edition"))||!Boolean.FALSE.equals(d.get("installation_performed"))||!Boolean.FALSE.equals(d.get("old_reports_refreshed")))throw new NextflowProcess.Unavailable("Unqualified scran runtime profile; no edition substitution or binding refresh");
        for(String n:List.of("probe.R","original_guard.R"))if(!asset(n).equals(fingerprint(object(d.get("probe_assets")).get(n),8_388_608)))throw new IOException("scran source verifier identity changed "+n);
        if(!asset("LOCK.json").equals(fingerprint(d.get("profile"),8_388_608))||!asset("bind_runtime.py").equals(fingerprint(d.get("binder"),8_388_608)))throw new IOException("scran profile/binder differs; diagnose before a new independent binding");
    }
}
