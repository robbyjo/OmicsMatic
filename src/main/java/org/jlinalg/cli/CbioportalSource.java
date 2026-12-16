/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.net.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.regex.*;

/** Immutable DataHub downloads. Git blob sizes and hashes apply to pointers, LFS hashes to data. */
final class CbioportalSource {
    record Entry(String name,String type,String sha,long bytes) {}
    record Artifact(String path,String gitBlob,String lfsOid,long bytes,String sha256) {}
    private static final String REPO="cBioPortal/datahub";
    private static final int MAX_INDEX=16*1024*1024;
    private static final Pattern POINTER=Pattern.compile("version https://git-lfs.github.com/spec/v1\\noid sha256:([0-9a-f]{64})\\nsize ([0-9]+)\\n?");
    final Path source;
    final Map<String,Entry> files=new TreeMap<>();
    final Map<String,Artifact> used=new TreeMap<>();
    private final Path replay;
    private final String study,revision;
    private long remaining;
    private final long archiveLimit;
    final List<String> archiveFallbacks=new ArrayList<>();
    CbioportalSource(String study,String revision,long limit,Path dir,Path replay) throws IOException {
        this.study=id(study); this.revision=revision;
        if (!revision.matches("[a-f0-9]{40}")) throw new IOException("Supply the complete lowercase 40-character DataHub commit with --revision");
        if (limit<1) throw new IOException("--max-bytes must be positive");
        remaining=limit; archiveLimit=limit; this.replay=replay;
        source=Files.createDirectory(dir.resolve("source"));
        Files.createDirectories(source.resolve(".index"));
        if (replay!=null) {
            if (!Files.isDirectory(replay)) throw new NoSuchFileException(replay.toString());
            if (!Files.readString(replay.resolve(".index/release")).equals(release()))
                throw new IOException("Offline source release differs from the requested study/revision");
        }
        Files.writeString(source.resolve(".index/release"),release());
        for (Entry entry:listing("")) {
            if (entry.name().equals("case_lists") && entry.type().equals("dir"))
                for (Entry item:listing("case_lists")) add("case_lists/",item);
            else add("",entry);
        }
    }
    private String release() {return REPO+"\n"+study+"\n"+revision+"\n";}
    static String id(String value) throws IOException {
        if(value==null || !value.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,199}") || value.endsWith("."))
            throw new IOException("Invalid DataHub identifier or filename: "+value);
        return value;
    }
    private void add(String prefix,Entry entry) throws IOException {
        if (!entry.type().equals("file")) return;
        String key=prefix+entry.name();
        if(files.put(key,entry)!=null) throw new IOException("Duplicate DataHub entry "+key);
    }
    private List<Entry> listing(String sub) throws IOException {
        String path=".index/"+(sub.isEmpty()?"study":"cases")+".json";
        String url="https://api.github.com/repos/"+REPO+"/contents/public/"+study+(sub.isEmpty()?"":"/"+sub)+"?ref="+revision;
        Path index=source.resolve(path);
        if(replay==null) download(url,index,MAX_INDEX,false);
        else copy(replay.resolve(path),index,MAX_INDEX);
        var entries=JsonParser.parseString(Files.readString(index)).getAsJsonArray();
        // GitHub Contents caps a directory at 1,000 rows and does not paginate it.
        if(entries.size()>=1000) throw new IOException("DataHub directory reached the 1,000-entry Contents limit; select a complete supported study");
        var results=new ArrayList<Entry>();
        for(var item:entries) {
            var object=item.getAsJsonObject();
            String name=id(object.get("name").getAsString());
            if(!object.get("path").getAsString().equals("public/"+study+"/"+(sub.isEmpty()?"":sub+"/")+name))
                throw new IOException("Unexpected release index path for "+name);
            String sha=object.get("sha").getAsString();
            long bytes=object.get("size").getAsLong();
            if(!sha.matches("[a-f0-9]{40}") || bytes<0) throw new IOException("Invalid DataHub index entry "+name);
            results.add(new Entry(name,object.get("type").getAsString(),sha,bytes));
        }
        return results;
    }
    Path obtain(String path) throws IOException {
        Entry entry=files.get(path);
        if(entry==null) throw new IOException("Pinned study metadata references absent file: "+path);
        Path dest=source.resolve(path);
        if(used.containsKey(path)) return dest;
        Files.createDirectories(dest.getParent());
        String suffix="/"+revision+"/public/"+study+"/"+path;
        Path pointer=source.resolve(".index/pointers").resolve(path);
        Path replayPointer=replay==null?null:replay.resolve(".index/pointers").resolve(path);
        boolean cachedPointer=replayPointer!=null && Files.isRegularFile(replayPointer);
        if (!cachedPointer && entry.bytes()>Math.max(remaining,256))
            throw limit(path,entry.bytes());
        if(replay==null) download("https://raw.githubusercontent.com/"+REPO+suffix,dest,entry.bytes(),false);
        else copy(cachedPointer ? replayPointer:replay.resolve(path),dest,entry.bytes());
        if(Files.size(dest)!=entry.bytes() || !gitHash(dest).equals(entry.sha()))
            throw new IOException("Git blob hash/size mismatch for "+path+"; restore the original pinned data");
        String oid="";
        long bytes=entry.bytes();
        if(bytes<=256) {
            String value=new String(Files.readAllBytes(dest),StandardCharsets.US_ASCII);
            if(value.startsWith("version https://git-lfs.github.com/")) {
                Matcher m=POINTER.matcher(value);
                if(!m.matches()) throw new IOException("Unsupported Git LFS pointer in "+path);
                oid=m.group(1);bytes=Long.parseLong(m.group(2));
                if(bytes>remaining) throw limit(path,bytes);
                Files.createDirectories(pointer.getParent());
                Files.move(dest,pointer);
                if(replay!=null) copy(replay.resolve(path),dest,bytes);
                else if(!download("https://media.githubusercontent.com/media/"+REPO+suffix,dest,bytes,true)) {
                    String archiveUrl="https://datahub.assets.cbioportal.org/"+study+".tar.gz";
                    Path archive=Files.createTempFile(source,".study-",".tar.gz");
                    try {
                        download(archiveUrl,archive,archiveLimit,false);
                        CbioportalArchive.extract(archive,study+"/"+path,bytes,archiveLimit,dest);
                        if(!FollowupSupport.hash(dest).equals(oid))
                            throw new VariantScoreAnalysis.Unavailable("The official bulk archive differs from pinned Git LFS object "+oid+" for "+path+". Restore the original pinned source cache");
                        archiveFallbacks.add(archiveUrl+"#"+study+"/"+path);
                    } finally {Files.deleteIfExists(archive);}
                }
            }
        }
        if(bytes>remaining) throw limit(path,bytes);
        String sha=FollowupSupport.hash(dest);
        if(Files.size(dest)!=bytes || (!oid.isEmpty() && !oid.equals(sha)))
            throw new IOException("Git LFS hash/size mismatch for "+path+"; restore the original pinned data");
        remaining-=bytes;
        used.put(path,new Artifact(path,entry.sha(),oid,bytes,sha));
        return dest;
    }
    private static IOException limit(String path,long bytes) {
        return new IOException("The selected data exceed --max-bytes at "+path+" ("+bytes+" bytes). Select fewer profiles or raise the total byte budget");
    }
    static String gitHash(Path file) throws IOException {
        try {
            var hash=MessageDigest.getInstance("SHA-1");
            hash.update(("blob "+Files.size(file)+"\0").getBytes(StandardCharsets.US_ASCII));
            try(var input=new DigestInputStream(Files.newInputStream(file),hash)) {input.transferTo(OutputStream.nullOutputStream());}
            return HexFormat.of().formatHex(hash.digest());
        } catch(NoSuchAlgorithmException impossible) {throw new AssertionError(impossible);}
    }
    private static void copy(Path from,Path to,long limit) throws IOException {
        if(Files.size(from)>limit) throw new IOException("Cached file exceeds its declared byte bound: "+from);
        Files.copy(from,to);
    }
    private static boolean download(String address,Path to,long bound,boolean allowMissing) throws IOException {
        for(int attempt=1;attempt<=3;attempt++) {
            HttpURLConnection conn=(HttpURLConnection)URI.create(address).toURL().openConnection();
            conn.setConnectTimeout(15000);conn.setReadTimeout(45000);
            conn.setRequestProperty("User-Agent","OmicsMatic-public-DataHub/1");
            try {
                int status=conn.getResponseCode();
                if(status!=200) {
                    if(allowMissing && status==404) return false;
                    if(attempt<3 && (status==408||status==429||status>=500)) {
                        int wait=conn.getHeaderFieldInt("Retry-After",attempt);
                        if(wait<=5) {pause(Math.max(1,wait));continue;}
                    }
                    throw new VariantScoreAnalysis.Unavailable("Public DataHub returned HTTP "+status+" for "+address+". Check the pinned release or network/rate limit, then retry or supply a verified --source-dir");
                }
                if(conn.getContentLengthLong()>bound) throw new IOException("Response exceeds declared byte bound at "+address);
                try(var in=conn.getInputStream();var out=Files.newOutputStream(to)) {
                    long received=0;
                    byte[] buffer=new byte[65536];int n;
                    while((n=in.read(buffer))!=-1) {
                        received+=n;
                        if(received>bound) throw new IOException("Response exceeds declared byte bound at "+address);
                        out.write(buffer,0,n);
                    }
                }
                return true;
            } catch(SocketException|SocketTimeoutException|UnknownHostException ex) {
                if(attempt==3) throw new VariantScoreAnalysis.Unavailable("Public DataHub connection failed: "+ex.getMessage()+". Check network access or use a verified --source-dir");
                pause(attempt);
            } finally {conn.disconnect();}
        }
        throw new IOException("DataHub download did not complete");
    }
    private static void pause(int seconds) throws IOException {
        try {Thread.sleep(seconds*1000L);}
        catch(InterruptedException ex) {Thread.currentThread().interrupt();throw new IOException("DataHub download interrupted",ex);}
    }
}
