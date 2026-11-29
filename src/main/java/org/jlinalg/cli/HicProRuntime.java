/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact original source/package family and complete locally sealed Linux runtime. No installation. */
final class HicProRuntime {
    private HicProRuntime(){ }
    static final String RESOURCE="/org/jlinalg/omics/hicpro310/";
    static final Pin LOCK_PIN=new Pin(101770,"48bc84e14fd145048dcfb8f8fc6bb25fce7d42657fdcd9e0844e5ca5ef15a1c0");
    record Stamp(Path path,Object key,long size,long modified,int mode) {
        static Stamp take(Path path)throws IOException{var a=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);return new Stamp(path,a.fileKey(),a.size(),a.lastModifiedTime().toMillis(),NextflowFiles.mode(path));}
        void verify()throws IOException{if(!equals(take(path)))throw new IOException("Original HiC-Pro critical runtime/host file changed: "+path);}
    }
    record Context(Path home,Path report,Pin reportPin,Map<?,?> metadata,List<Stamp> critical,Map<String,String> symbolicLinks) {
        Context{critical=List.copyOf(critical);symbolicLinks=Map.copyOf(symbolicLinks);}
        Path program(){return home.resolve("HiC-Pro_3.1.0/bin/HiC-Pro");}
        Path python(){return home.resolve("dependencies/bin/python");}
        Path samtools(){return home.resolve("dependencies/bin/samtools");}
        Path bowtieBuild(){return home.resolve("dependencies/bin/bowtie2-build");}
        void fastVerify()throws IOException{
            for(var stamp:critical)stamp.verify();
            for(var e:symbolicLinks.entrySet())if(!Files.isSymbolicLink(home.resolve(e.getKey()))||!Files.readSymbolicLink(home.resolve(e.getKey())).toString().equals(e.getValue()))throw new IOException("Original HiC-Pro runtime link changed: "+e.getKey());
        }
        void verify(Runnable cancellation)throws IOException{
            if(!open(home,report,cancellation).reportPin().equals(reportPin))throw new IOException("Original completed HiC-Pro setup report changed during execution");
        }
        Map<String,String> environment(int threads){
            var env=new LinkedHashMap<String,String>();env.put("PATH",home.resolve("dependencies/bin")+":"+home.resolve("build-helpers/bin")+":/usr/bin:/bin");
            env.put("LANG","C.UTF-8");env.put("LC_ALL","C.UTF-8");env.put("TZ","UTC");env.put("PYTHONDONTWRITEBYTECODE","1");
            for(String name:List.of("R_ENVIRON_USER","R_PROFILE_USER","R_ENVIRON_SITE","R_PROFILE_SITE"))env.put(name,"/dev/null");
            for(String name:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"))env.put(name,Integer.toString(threads));return Map.copyOf(env);
        }
        Map<String,Object> provenance(){return Map.of("profile",metadata.get("profile"),"source_commit",metadata.get("source_commit"),"runtime_home",home.toString(),"setup_report",report.toString(),"setup_report_identity",reportPin,"lock_identity",LOCK_PIN,"complete_regular_files",objectSize(metadata.get("files")),"complete_symbolic_links",objectSize(metadata.get("links")),"complete_external_files",objectSize(metadata.get("external_files")),"hashes_authenticate_execution_history",false);}
    }
    private static int objectSize(Object value){return value instanceof Map<?,?> m?m.size():-1;}
    static Map<?,?> lock()throws IOException {
        try(var input=HicProRuntime.class.getResourceAsStream(RESOURCE+"LOCK.json")){
            if(input==null)throw new NextflowProcess.Unavailable("Packaged original HiC-Pro runtime lock is missing; build the complete current executable JAR");byte[] raw=input.readNBytes(1048577);if(raw.length>1048576||!new Pin(raw.length,sha(raw)).equals(LOCK_PIN))throw new IOException("Packaged original HiC-Pro lock differs");return object(SimpleJson.parse(utf8(raw)));
        }
    }
    static void linux()throws IOException {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Original HiC-Pro3.1.0 execution requires x86_64 Linux, including Linux Java inside WSL; Windows supports saved native verification");
        String release=Files.readString(Path.of("/etc/os-release"),StandardCharsets.UTF_8);
        if(!release.matches("(?s).*\\bID=ubuntu(?:\\r?\\n|$).*")||!release.matches("(?s).*\\bVERSION_ID=\"24\\.04\"(?:\\r?\\n|$).*"))throw new NextflowProcess.Unavailable("This original HiC-Pro runtime profile requires Ubuntu24.04; use a permitted qualified profile or keep analysis skipped");
    }
    static Context open(Path suppliedHome,Path suppliedReport,Runnable cancellation)throws IOException {
        linux();Path home=suppliedHome.toAbsolutePath().normalize(),report=suppliedReport.toAbsolutePath().normalize();
        if(!Files.isDirectory(home,LinkOption.NOFOLLOW_LINKS)||!Files.isRegularFile(report,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Completed private HiC-Pro3.1.0 runtime or setup report is missing. Complete permitted separate setup or retain SKIP3 and skip the dependent analysis");
        directory(home);if(!home.toRealPath().equals(home)||!report.toRealPath().equals(report))throw new IOException("Require canonical physical original HiC-Pro home/setup paths");
        Pin reportPin=pin(report,67108864,cancellation);var metadata=object(json(report,67108864));var lock=lock();
        if(integer(metadata.get("schema_version"),1,1)!=1||!lock.get("profile").equals(metadata.get("profile"))||!lock.get("source_commit").equals(metadata.get("source_commit"))||!home.toString().equals(metadata.get("home"))||!Boolean.TRUE.equals(metadata.get("source_and_dependencies_sealed_after_health"))||integer(metadata.get("standalone_ldd_unresolved_object_count"),0,0)!=0)throw new IOException("Original HiC-Pro completed setup declaration differs from the selected source/profile");
        var files=object(metadata.get("files"));var links=object(metadata.get("links"));var dirs=object(metadata.get("directories"));var population=object(lock.get("installed_population"));
        if(files.size()!=integer(population.get("regular_files"),1,150000)||links.size()!=integer(population.get("symbolic_links"),0,150000)||dirs.size()!=integer(population.get("directories"),0,150000))throw new IOException("Original HiC-Pro installed member population differs");
        var kinds=new TreeMap<String,String>();var foundFiles=new HashSet<String>();var foundLinks=new HashSet<String>();var foundDirs=new HashSet<String>();var critical=new ArrayList<Stamp>();var symbolic=new LinkedHashMap<String,String>();
        try(var walk=Files.walk(home)){
            var iterator=walk.iterator();int count=0;
            while(iterator.hasNext()){
                cancellation.run();Path path=iterator.next();if(path.equals(home))continue;if(++count>180000)throw new IOException("Whole HiC-Pro runtime traversal capacity exceeded");String name=member(home.relativize(path).toString().replace('\\','/'));
                if(Files.isSymbolicLink(path)){
                    var row=object(links.get(name));keys(row,"target","mode");String target=text(row.get("target"));if(!Files.readSymbolicLink(path).toString().equals(target)||mode(path)!=integer(row.get("mode"),0,0777))throw new IOException("Original HiC-Pro installed link differs: "+name);foundLinks.add(name);symbolic.put(name,target);kinds.put(name,"symlink");
                }else if(Files.isDirectory(path,LinkOption.NOFOLLOW_LINKS)){
                    if(mode(path)!=integer(dirs.get(name),0,0777))throw new IOException("Original HiC-Pro installed directory differs: "+name);foundDirs.add(name);kinds.put(name,"directory");
                }else{
                    var row=object(files.get(name));keys(row,"bytes","sha256","mode");if(!pin(path,2000000000L,cancellation).equals(fingerprint(row,2000000000L))||mode(path)!=integer(row.get("mode"),0,0777))throw new IOException("Original HiC-Pro installed file differs: "+name);foundFiles.add(name);kinds.put(name,"file");
                    if(name.startsWith("HiC-Pro_3.1.0/")||name.startsWith("dependencies/bin/")||name.startsWith("dependencies/lib/R/bin/"))critical.add(Stamp.take(path));
                }
            }
        }
        if(!foundFiles.equals(files.keySet())||!foundLinks.equals(links.keySet())||!foundDirs.equals(dirs.keySet()))throw new IOException("Original HiC-Pro runtime has missing/unlisted members");
        var family=new StringBuilder();kinds.forEach((n,k)->family.append(k).append('\t').append(n).append('\n'));
        if(!sha(family.toString().getBytes(StandardCharsets.UTF_8)).equals(population.get("sha256")))throw new IOException("Original locked HiC-Pro runtime file-family identity differs");
        for(var e:object(lock.get("original_source_files")).entrySet()){
            String name=member(text(e.getKey()));var wanted=object(e.getValue());Path path=home.resolve("HiC-Pro_3.1.0").resolve(name);
            if("120000".equals(wanted.get("git_mode"))){byte[] raw=Files.readSymbolicLink(path).toString().getBytes(StandardCharsets.UTF_8);if(!new Pin(raw.length,sha(raw)).equals(fingerprint(wanted,67108864)))throw new IOException("Original HiC-Pro Git link changed: "+name);}
            else if(!pin(path,67108864,cancellation).equals(fingerprint(wanted,67108864))||Files.isExecutable(path)!=wanted.get("git_mode").equals("100755"))throw new IOException("Original unmodified HiC-Pro source differs: "+name);
        }
        for(var familyEntry:object(lock.get("conda_packages")).entrySet()){
            String folder=member(text(familyEntry.getKey()));var expected=object(familyEntry.getValue());var seen=new HashSet<String>();
            try(var stream=Files.list(home.resolve(folder).resolve("conda-meta"))){
                for(Path p:stream.filter(f->f.getFileName().toString().endsWith(".json")).toList()){
                    var row=object(json(p,16777216));String name=text(row.get("name"));if(!seen.add(name)||!expected.containsKey(name))throw new IOException("Unknown/duplicate original HiC-Pro package: "+name);var wanted=object(expected.get(name));
                    for(String key:List.of("version","build","sha256"))if(!wanted.get(key).equals(row.get(key)))throw new IOException("Original HiC-Pro locked package differs: "+folder+"/"+name+"/"+key);
                }
            }
            if(!seen.equals(expected.keySet()))throw new IOException("Incomplete original HiC-Pro package family: "+folder);
        }
        var external=object(metadata.get("external_files"));if(external.size()<1||external.size()>4096||!external.containsKey("/etc/os-release"))throw new IOException("Invalid complete original HiC-Pro external dependency family");
        for(var e:external.entrySet()){
            Path path=Path.of(text(e.getKey()));var wanted=object(e.getValue());if(!path.isAbsolute()||!path.normalize().equals(path)||path.startsWith(home)||!path.toRealPath().toString().equals(wanted.get("real_path"))||!pin(path.toRealPath(),2000000000L,cancellation).equals(fingerprint(wanted,2000000000L))||mode(path.toRealPath())!=integer(wanted.get("mode"),0,0777))throw new IOException("Original HiC-Pro host dependency differs: "+path);critical.add(Stamp.take(path.toRealPath()));
        }
        var helpers=object(metadata.get("helpers"));if(!helpers.keySet().equals(new HashSet<>(strings(lock.get("required_host_helpers")))))throw new IOException("Original HiC-Pro helper family differs");
        for(var e:helpers.entrySet()){Path path=Path.of(text(e.getValue()));if(!path.isAbsolute()||!Files.isExecutable(path)||!path.toRealPath().startsWith(home)&&!external.containsKey(path.toString()))throw new NextflowProcess.Unavailable("Original HiC-Pro helper is missing/forbidden/unbound: "+e.getKey()+". Complete permitted exact setup or keep analysis skipped");}
        validateConfiguration(home);critical.add(Stamp.take(report));if(!pin(report,67108864,cancellation).equals(reportPin))throw new IOException("Original HiC-Pro setup report changed while binding");return new Context(home,report,reportPin,metadata,critical,symbolic);
    }
    private static void validateConfiguration(Path home)throws IOException {
        Path source=home.resolve("HiC-Pro_3.1.0"),bin=home.resolve("dependencies/bin");var expected=new LinkedHashMap<String,String>();
        for(String name:List.of("R_PATH","BOWTIE2_PATH","SAMTOOLS_PATH","PYTHON_PATH"))expected.put(name,bin.toString());
        expected.put("INSTALL_PATH",source.toString());expected.put("SCRIPTS",source.resolve("scripts").toString());expected.put("SOURCES",source.resolve("scripts/src").toString());expected.put("ANNOT_DIR",source.resolve("annotation").toString());expected.put("CLUSTER_SCRIPT",source.resolve("scripts/make_torque_script.sh").toString());
        var actual=new LinkedHashMap<String,String>();for(String line:utf8(bytes(source.resolve("config-system.txt"),1048576)).split("\\R")){String row=line.strip();if(row.isEmpty()||row.startsWith("#"))continue;int equal=row.indexOf('=');if(equal<1||actual.put(row.substring(0,equal).strip(),row.substring(equal+1).strip())!=null)throw new IOException("Invalid generated original HiC-Pro system configuration");}
        if(!actual.equals(expected))throw new IOException("Original configured HiC-Pro paths differ; source code is never patched to repair an installation");
    }
}
