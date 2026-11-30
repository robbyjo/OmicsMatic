/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original complete GATK JAR plus observed whole JDK and linked-host binding. */
final class Mutect2Runtime {
    private Mutect2Runtime() { }
    static final Pin GATK=new Pin(426730186,"882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365");
    static final String RESOURCE="/org/jlinalg/omics/mutect2/";
    static final List<String> ASSETS=List.of("PROFILE.json","bind_runtime.py","LICENSE-APACHE-2.0.txt","request-example.json");
    static byte[] resource(String name)throws IOException {
        try(var in=Mutect2Runtime.class.getResourceAsStream(RESOURCE+name)) {
            if(in==null)throw new IOException("Missing packaged Mutect2 setup asset "+name);
            byte[] b=in.readNBytes(4_194_305);if(b.length>4_194_304)throw new IOException("Mutect2 setup resource capacity exceeded");return b;
        }
    }
    static Pin asset(String name)throws IOException {byte[] b=resource(name);return new Pin(b.length,sha(b));}
    static void requireLinux()throws NextflowProcess.Unavailable {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))
            throw new NextflowProcess.Unavailable("Original Mutect2 execution requires qualified Linux x86_64 Java; saved native verification supports Windows");
    }
    record Bound(Path file,Path java,Path jar,Pin identity,Map<?,?> declaration) {
        void verify(Runnable check)throws IOException {
            if(!pin(file,16_777_216,check).equals(identity))throw new IOException("Original Mutect2 runtime binding changed");
            verifyPayload(declaration,check);
        }
    }
    static Bound open(Path file,Runnable check)throws IOException {
        requireLinux();if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing permitted Mutect2 runtime binding; export setup, bind existing exact prerequisites separately or skip dependent analysis");
        Pin identity=pin(file,16_777_216,check);var d=object(json(file,16_777_216));validateDeclaration(d);
        if(!System.getProperty("os.version").equals(d.get("kernel")))throw new NextflowProcess.Unavailable("Mutect2 binding host/kernel differs; retain old evidence and perform separate permitted setup on the intended host");
        Path java=Path.of(text(d.get("java"))),jar=Path.of(text(d.get("runtime_jar")));
        if(!Files.isExecutable(java))throw new NextflowProcess.Unavailable("Declared original Mutect2 Java execution missing or forbidden");
        Path report=file.getParent();var complete=object(json(report.resolve("COMPLETED.json"),65536));
        if(!"BOUND_ORIGINAL4700_JAR_FULL_JDK_AND_LINKED_HOST_FILES_NO_ANALYSIS".equals(complete.get("status"))||!identity.equals(fingerprint(complete.get("binding"),16_777_216))||Files.exists(report.resolve("FAILURE.json")))throw new IOException("Incomplete or failed original Mutect2 runtime setup");
        if(!pin(report.resolve("probe.json"),4_194_304,check).equals(fingerprint(d.get("probe"),4_194_304)))throw new IOException("Original Mutect2 load-probe evidence differs");
        var b=new Bound(file,java,jar,identity,d);b.verify(check);return b;
    }
    static void validateDeclaration(Map<?,?> d)throws IOException {
        keys(d,"kind","version","kernel","java_home","java","java_home_mode","java_files","external_java_roots","host_files","runtime_jar","jar_identity","profile","binder","probe","installation_performed","old_reports_refreshed","whole_goal_complete");
        if(!"BOUND_ORIGINAL_GATK_MUTECT2_RUNTIME".equals(d.get("kind"))||!"4.7.0.0".equals(d.get("version"))||!Boolean.FALSE.equals(d.get("installation_performed"))||!Boolean.FALSE.equals(d.get("old_reports_refreshed")))throw new NextflowProcess.Unavailable("Unqualified exact original Mutect2 runtime declaration");
        for(String key:List.of("java_home","java","runtime_jar"))Mutect2Request.unix(d.get(key));
        if(!text(d.get("java")).equals(text(d.get("java_home"))+"/bin/java")||!GATK.equals(fingerprint(d.get("jar_identity"),1_000_000_000)))throw new IOException("Complete original GATK JAR/Java identity differs");
        if(!asset("PROFILE.json").equals(fingerprint(d.get("profile"),4_194_304))||!asset("bind_runtime.py").equals(fingerprint(d.get("binder"),4_194_304)))throw new IOException("Original Mutect2 profile/binder differs; preserve prior evidence and diagnose before NEW setup");
        if(object(d.get("java_files")).isEmpty()||object(d.get("host_files")).isEmpty())throw new IOException("Incomplete original Mutect2 JDK/host census");
    }
    static Map<?,?> verifyCaptured(Path root,Runnable check)throws IOException {
        var d=object(json(root.resolve("runtime-binding.json"),16_777_216));validateDeclaration(d);
        var complete=object(json(root.resolve("COMPLETED.json"),65536));
        if(!"BOUND_ORIGINAL4700_JAR_FULL_JDK_AND_LINKED_HOST_FILES_NO_ANALYSIS".equals(complete.get("status"))||!pin(root.resolve("runtime-binding.json"),16_777_216,check).equals(fingerprint(complete.get("binding"),16_777_216)))throw new IOException("Saved original Mutect2 setup completion/binding differs");
        if(!pin(root.resolve("probe.json"),4_194_304,check).equals(fingerprint(d.get("probe"),4_194_304)))throw new IOException("Saved original Mutect2 runtime probe differs");
        var probe=object(json(root.resolve("probe.json"),4_194_304));keys(probe,"status","probes","scientific_analysis_performed");
        if(!"ORIGINAL_GATK_AND_JAVA_LOAD_ONLY".equals(probe.get("status"))||!Boolean.FALSE.equals(probe.get("scientific_analysis_performed"))||list(probe.get("probes")).size()!=2)throw new IOException("Saved original Mutect2 setup load scope differs");
        var labels=new HashSet<String>();
        for(Object item:list(probe.get("probes"))) {
            var row=object(item);keys(row,"label","argv","exit_code","stdout","stderr");String label=text(row.get("label"));
            if(!Set.of("java","gatk").contains(label)||!labels.add(label)||integer(row.get("exit_code"),0,0)!=0)throw new IOException("Saved original runtime load probe failed/incomplete");
            List<String> argv=label.equals("java")?List.of(text(d.get("java")),"-version"):List.of(text(d.get("java")),"-Xmx512m","-XX:ActiveProcessorCount=1","-jar",text(d.get("runtime_jar")),"--version");
            HicProBundle.same(row.get("argv"),argv,"Saved original GATK/Java version command differs");
            for(String stream:List.of("stdout","stderr"))if(!pin(root.resolve(label+"."+stream),4_194_304,check).equals(fingerprint(row.get(stream),4_194_304)))throw new IOException("Saved original runtime load output changed");
        }
        String text=utf8(bytes(root.resolve("gatk.stdout"),4_194_304))+utf8(bytes(root.resolve("gatk.stderr"),4_194_304));
        if(!text.contains("The Genome Analysis Toolkit (GATK) v4.7.0.0"))throw new IOException("Saved original GATK version evidence differs");
        return d;
    }
    private static void state(Path p,Map<?,?> row,Runnable check)throws IOException {
        check.run();String kind=text(row.get("kind"));
        if(kind.equals("symlink")) {
            keys(row,"kind","target","resolved","exists");
            if(!Files.isSymbolicLink(p)||!Files.readSymbolicLink(p).toString().equals(text(row.get("target")))||Files.exists(p)!=Boolean.TRUE.equals(row.get("exists")))throw new IOException("Original JDK symbolic link changed: "+p);
            if(Files.exists(p)&&!p.toRealPath().toString().equals(text(row.get("resolved"))))throw new IOException("Original JDK resolved link changed: "+p);
        }else if(kind.equals("directory")) {
            keys(row,"kind","mode");directory(p);
            if(mode(p)!=integer(row.get("mode"),0,0777))throw new IOException("Original JDK directory mode changed: "+p);
        }else if(kind.equals("file")) {
            keys(row,"kind","mode","bytes","sha256");
            if(mode(p)!=integer(row.get("mode"),0,0777)||!pin(p,2_000_000_000L,check).equals(fingerprint(row,2_000_000_000L)))throw new IOException("Original complete JDK/host file changed: "+p);
        }else throw new IOException("Unsupported original JDK member kind");
    }
    private static void tree(Path root,Map<?,?> expected,Runnable check)throws IOException {
        directory(root);var seen=new HashSet<String>();
        try(var walk=Files.walk(root)) {var iterator=walk.iterator();while(iterator.hasNext()) {
            Path p=iterator.next();if(p.equals(root))continue;if(seen.size()>=100_000)throw new IOException("Complete original JDK member capacity exceeded");
            String n=member(root.relativize(p).toString());state(p,object(expected.get(n)),check);seen.add(n);
        }}
        if(!seen.equals(expected.keySet()))throw new IOException("Complete original JDK member population changed");
    }
    static void verifyPayload(Map<?,?> d,Runnable check)throws IOException {
        if(!pin(Path.of(text(d.get("runtime_jar"))),1_000_000_000,check).equals(GATK))throw new IOException("Original complete GATK JAR changed");
        Path jdk=Path.of(text(d.get("java_home")));if(mode(jdk)!=integer(d.get("java_home_mode"),0,0777))throw new IOException("Original JDK root mode changed");tree(jdk,object(d.get("java_files")),check);
        for(var e:object(d.get("external_java_roots")).entrySet()) {
            Path p=Path.of(Mutect2Request.unix(e.getKey()));var row=object(e.getValue());keys(row,"root","files");state(p,object(row.get("root")),check);
            if(row.get("files")!=null)tree(p,object(row.get("files")),check);
        }
        for(var e:object(d.get("host_files")).entrySet())state(Path.of(Mutect2Request.unix(e.getKey())),object(e.getValue()),check);
    }
}
