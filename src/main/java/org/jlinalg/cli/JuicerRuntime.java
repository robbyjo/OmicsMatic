/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact unmodified source/JDK/Tools runtime and named critical host prerequisites. */
final class JuicerRuntime {
    private JuicerRuntime(){ }
    static final String RESOURCE="/org/jlinalg/omics/juicer16-workflow/";
    static final Pin LOCK_PIN=new Pin(157182,"9e41c2aa9604211c02dd7aa6ad9a52336c14391d5e3558e410444ec8be395f0a");
    static byte[] resource(String name)throws IOException {
        try(var input=JuicerRuntime.class.getResourceAsStream(RESOURCE+name)){
            if(input==null)throw new IOException("Missing packaged original Juicer asset: "+name);byte[] value=input.readNBytes(2097153);if(value.length>2097152)throw new IOException("Juicer setup asset exceeds capacity");return value;
        }
    }
    static Map<?,?> lock()throws IOException {
        byte[] raw=resource("LOCK.json");if(!new Pin(raw.length,sha(raw)).equals(LOCK_PIN))throw new IOException("Packaged original Juicer runtime profile changed");return object(SimpleJson.parse(utf8(raw)));
    }
    record Context(Path home,Path locale,Path bwa,Path report,Pin reportPin,Map<?,?> declaration) {
        Path application(){return home.resolve("application");}
        Path program(){return application().resolve("scripts/juicer.sh");}
        Path generator(){return home.resolve("source/juicer-f866383d66f780d98de2c1267703b4d3473f6250/misc/generate_site_positions.py");}
        Map<String,String> environment(){return Map.of("PATH",home.resolve("bin")+":/usr/bin:/bin","JAVA_HOME",home.resolve("java8/jdk8u514-b01").toString(),"LOCPATH",locale.toString(),"LC_ALL","C","LANG","C","TZ","UTC","PYTHONDONTWRITEBYTECODE","1");}
        void verify(Runnable check)throws IOException {
            try{Context current=open(report,check);if(!current.reportPin().equals(reportPin))throw new IOException("Original Juicer binding changed during execution");}
            catch(NextflowProcess.Unavailable missing){throw new IOException("Previously bound Juicer prerequisites became unavailable; no complete result",missing);}
        }
    }
    static Context open(Path report,Runnable check)throws IOException {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Original Juicer CPU execution requires qualified Linux x86_64; portable native verification supports Windows");
        if(!Files.isRegularFile(report,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing completed Juicer runtime binding. Export setup, prepare the permitted exact runtime, and skip dependent analysis until binding succeeds");
        Pin reportPin=pin(report,4194304,check);var d=object(json(report,4194304));
        keys(d,"schema_version","kind","profile","binder","runtime_home","locale_home","bwa","host_architecture","probes","created_utc","installation_performed","old_reports_refreshed");integer(d.get("schema_version"),1,1);
        if(!"BOUND_ORIGINAL_JUICER16_CPU11902".equals(d.get("kind"))||!"x86_64".equals(d.get("host_architecture"))||!LOCK_PIN.equals(fingerprint(d.get("profile"),2097152)))throw new NextflowProcess.Unavailable("Unqualified original Juicer runtime profile; use the exported exact setup and NEW binding");
        if(!Boolean.FALSE.equals(d.get("installation_performed"))||!Boolean.FALSE.equals(d.get("old_reports_refreshed")))throw new IOException("Binding declares an unsupported installation/identity refresh");
        byte[] binder=resource("bind_runtime.py");if(!new Pin(binder.length,sha(binder)).equals(fingerprint(d.get("binder"),2097152)))throw new IOException("Saved Juicer binding was produced by a different binder");
        Path home=directory(path(d.get("runtime_home"))),locale=directory(path(d.get("locale_home"))),bwa=path(d.get("bwa"));JuicerRequest.shellPath(home);JuicerRequest.shellPath(locale);JuicerRequest.shellPath(bwa);
        var profile=lock();var expectedFiles=object(profile.get("runtime_files"));var expectedLinks=object(profile.get("runtime_links"));var directories=new HashSet<>(strings(profile.get("runtime_directories")));
        var foundFiles=new HashSet<String>();var foundLinks=new HashSet<String>();var foundDirectories=new HashSet<String>();int count=0;
        try(var walk=Files.walk(home)){var iterator=walk.iterator();while(iterator.hasNext()){
            check.run();Path p=iterator.next();if(p.equals(home))continue;if(++count>10000)throw new IOException("Unqualified extra Juicer runtime population");String n=member(home.relativize(p).toString());
            if(Files.isSymbolicLink(p)){Object raw=expectedLinks.get(n);if(raw==null||!Files.readSymbolicLink(p).toString().equals(expand(text(raw),home,bwa)))throw new IOException("Original Juicer runtime link changed: "+n);foundLinks.add(n);}
            else if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS)){if(!directories.contains(n))throw new IOException("Unqualified runtime directory: "+n);foundDirectories.add(n);}
            else{Object raw=expectedFiles.get(n);if(raw==null)throw new IOException("Unexpected original runtime member: "+n);verifyFile(p,object(raw),check);foundFiles.add(n);}
        }}
        if(!foundFiles.equals(expectedFiles.keySet())||!foundLinks.equals(expectedLinks.keySet())||!foundDirectories.equals(directories))throw new IOException("Incomplete original Juicer runtime population");
        var localeFiles=object(profile.get("locale_files"));var foundLocale=new HashSet<String>();
        try(var walk=Files.walk(locale)){var iterator=walk.iterator();count=0;while(iterator.hasNext()){
            check.run();Path p=iterator.next();if(p.equals(locale))continue;if(++count>100)throw new IOException("Unqualified private locale population");if(Files.isSymbolicLink(p))throw new IOException("Unqualified locale alias");if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))continue;
            String n=member(locale.relativize(p).toString());Object raw=localeFiles.get(n);if(raw==null||!pin(p,10485760,check).equals(fingerprint(raw,10485760)))throw new IOException("Original private locale changed: "+n);foundLocale.add(n);
        }}
        if(!foundLocale.equals(localeFiles.keySet()))throw new IOException("Incomplete private source locale");
        if(!pin(bwa,100000000,check).equals(fingerprint(profile.get("classic_bwa"),100000000)))throw new IOException("Exact qualified classic BWA binary changed");
        for(var e:object(profile.get("qualified_host_files")).entrySet())verifyFile(Path.of(expand(text(e.getKey()),home,bwa)),object(e.getValue()),check);
        for(var e:object(profile.get("qualified_host_aliases")).entrySet())if(!Path.of(expand(text(e.getKey()),home,bwa)).toRealPath().equals(Path.of(expand(text(e.getValue()),home,bwa))))throw new IOException("Qualified critical Juicer host alias changed: "+e.getKey());
        for(Path prefix:List.of(home.resolve("bin"),Path.of("/usr/bin"),Path.of("/bin")))if(Files.exists(prefix.resolve("nvcc"),LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("This CPU profile requires a separate environment without nvcc in the original source PATH. The source automatically selects GPU HiCCUPS when nvcc exists; do not alter the original source or remove an unrelated installation");
        var probes=list(d.get("probes"));if(probes.size()!=3)throw new IOException("Incomplete original version probes");
        String[] names={"java8","bwa","juicer-tools"},markers={"1.8.0_514","0.7.17-r1188","Juicer Tools Version 1.19.02"};int[] exits={0,1,0};
        for(int i=0;i<names.length;i++){
            var probe=object(probes.get(i));keys(probe,"name","exit_code","stdout","stderr");if(!names[i].equals(probe.get("name"))||integer(probe.get("exit_code"),-1,255)!=exits[i])throw new IOException("Original version probe differs");var content=new StringBuilder();
            for(String kind:List.of("stdout","stderr")){Path p=report.getParent().resolve(names[i]+'.'+kind);if(!pin(p,1048576,check).equals(fingerprint(probe.get(kind),1048576)))throw new IOException("Original Juicer version evidence changed");content.append(utf8(bytes(p,1048576)));}if(content.indexOf(markers[i])<0)throw new IOException("Original required banner missing");
        }
        if(!pin(report,4194304,check).equals(reportPin))throw new IOException("Juicer runtime binding changed while read");return new Context(home,locale,bwa,report,reportPin,d);
    }
    private static String expand(String s,Path home,Path bwa){return s.replace("@RUNTIME@",home.toString()).replace("@BWA@",bwa.toString());}
    private static void verifyFile(Path p,Map<?,?> value,Runnable check)throws IOException {
        if(!pin(p,1000000000L,check).equals(fingerprint(value,1000000000L))||mode(p)!=(int)integer(value.get("mode"),0,0777))throw new IOException("Qualified original Juicer runtime/host file changed: "+p);
    }
    static Path path(Object value)throws IOException {Path p=Path.of(text(value));if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Canonical absolute Juicer path required");return p;}
}
