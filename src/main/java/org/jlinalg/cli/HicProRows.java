/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Native external row-multiset comparison; retains every duplicate, run and failed comparison. */
final class HicProRows {
    private HicProRows(){ }
    record Sorted(List<Path> runs,long rows,long bytes){Sorted{runs=List.copyOf(runs);}}
    static Sorted sort(Path input,Path newDirectory,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        Files.createDirectory(newDirectory);var runs=new ArrayList<Path>();var chunk=new ArrayList<String>();long rows=0,bytes=0,chunkCharacters=0;
        try(var lines=new HicProIo.Lines(input,capacity,false,cancellation)){
            String row;while((row=lines.next())!=null){if(++rows>Math.multiplyExact(capacity.reads(),2))throw new IOException("Complete original HiC-Pro row/paired-ID capacity exceeded");chunk.add(row);chunkCharacters=Math.addExact(chunkCharacters,row.length());if(chunk.size()==10000||chunkCharacters>=4194304){long added=write(chunk,newDirectory,runs,capacity);bytes=Math.addExact(bytes,added);if(bytes>capacity.bundleBytes())throw new IOException("Entire native HiC-Pro row-sort scratch capacity exceeded");chunk.clear();chunkCharacters=0;}}
            if(!chunk.isEmpty())bytes=Math.addExact(bytes,write(chunk,newDirectory,runs,capacity));
        }
        if(bytes>capacity.bundleBytes())throw new IOException("Complete native row-sort scratch capacity exceeded");int level=0;
        int members=runs.size();while(runs.size()>32){
            var combined=new ArrayList<Path>();
            for(int begin=0;begin<runs.size();begin+=32){
                cancellation.run();if(++members>capacity.bundleMembers())throw new IOException("Complete native sort and retained intermediate member capacity exceeded");var group=List.copyOf(runs.subList(begin,Math.min(runs.size(),begin+32)));Path path=newDirectory.resolve(String.format(Locale.ROOT,"merge-%04d-%08d.tsv",level,combined.size()));long produced=0;
                try(var merged=new Merge(new Sorted(group,0,0),capacity,cancellation);var output=new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW),65536)){
                    String row;while((row=merged.next())!=null){byte[] encoded=(row+'\n').getBytes(StandardCharsets.UTF_8);produced=Math.addExact(produced,encoded.length);if(produced>capacity.fileBytes()||encoded.length>capacity.bundleBytes()-bytes)throw new IOException("Complete native merge-run byte capacity exceeded");output.write(encoded);bytes=Math.addExact(bytes,encoded.length);}
                }
                combined.add(path);
            }
            runs=combined;level++;
        }
        return new Sorted(runs,rows,bytes);
    }
    static long distinct(Path input,Path output,Path newScratch,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        Sorted sorted=sort(input,newScratch,capacity,cancellation);long count=0,bytes=0;
        try(var merged=new Merge(sorted,capacity,cancellation);var writer=new BufferedOutputStream(Files.newOutputStream(output,StandardOpenOption.CREATE_NEW),65536)){
            String previous=null,row;while((row=merged.next())!=null){cancellation.run();if(row.equals(previous))continue;byte[] raw=(row+'\n').getBytes(StandardCharsets.UTF_8);bytes=Math.addExact(bytes,raw.length);if(bytes>capacity.fileBytes())throw new IOException("Complete distinct native key file exceeds capacity");writer.write(raw);previous=row;count++;}
        }
        return count;
    }
    private static long write(List<String> lines,Path directory,List<Path> runs,HicProRequest.Capacity capacity)throws IOException{
        lines.sort(Comparator.naturalOrder());if(runs.size()>=capacity.bundleMembers())throw new IOException("Native whole-row sort run population exceeds capacity");Path path=directory.resolve(String.format(Locale.ROOT,"run-%08d.tsv",runs.size()));long bytes=0;
        try(var output=new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW),65536)){for(String line:lines){byte[] encoded=(line+'\n').getBytes(StandardCharsets.UTF_8);bytes=Math.addExact(bytes,encoded.length);if(bytes>capacity.fileBytes())throw new IOException("Complete native sort-run byte capacity exceeded");output.write(encoded);}}
        runs.add(path);return bytes;
    }
    private record Head(String row,int run){ }
    private static final class Merge implements AutoCloseable {
        final List<HicProIo.Lines> readers=new ArrayList<>();final PriorityQueue<Head> queue=new PriorityQueue<>(Comparator.comparing(Head::row).thenComparingInt(Head::run));
        Merge(Sorted sorted,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
            try{for(Path p:sorted.runs()){var reader=new HicProIo.Lines(p,capacity,false,cancellation);int index=readers.size();readers.add(reader);String row=reader.next();if(row!=null)queue.add(new Head(row,index));}}
            catch(IOException|RuntimeException failure){try{close();}catch(IOException e){failure.addSuppressed(e);}throw failure;}
        }
        String next()throws IOException{if(queue.isEmpty())return null;var head=queue.remove();String row=readers.get(head.run()).next();if(row!=null)queue.add(new Head(row,head.run()));return head.row();}
        @Override public void close()throws IOException{IOException error=null;for(var r:readers)try{r.close();}catch(IOException e){if(error==null)error=e;else error.addSuppressed(e);}if(error!=null)throw error;}
    }
    static Map<String,Object> compare(Path expected,Path original,Path newScratch,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        Files.createDirectory(newScratch);Sorted a=sort(expected,newScratch.resolve("expected-runs"),capacity,cancellation),b=sort(original,newScratch.resolve("source-runs"),capacity,cancellation);if(a.rows()!=b.rows())throw new IOException("Complete native/original HiC-Pro class row population differs");long rows=0;
        try(var first=new Merge(a,capacity,cancellation);var second=new Merge(b,capacity,cancellation)){String row;while((row=first.next())!=null){cancellation.run();if(!row.equals(second.next()))throw new IOException("Native/original HiC-Pro full-row multiset differs at sorted row "+rows);rows++;}if(second.next()!=null)throw new IOException("Extra original HiC-Pro source rows");}
        return Map.of("rows",rows,"expected_sort_runs",a.runs().size(),"source_sort_runs",b.runs().size(),"every_duplicate_retained",true,"source_file_order_rewritten",false);
    }
    static Map<String,Object> subset(Path complete,Path selected,Path newScratch,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        Files.createDirectory(newScratch);Sorted a=sort(complete,newScratch.resolve("complete-runs"),capacity,cancellation),b=sort(selected,newScratch.resolve("selected-runs"),capacity,cancellation);long rows=0;
        try(var all=new Merge(a,capacity,cancellation);var part=new Merge(b,capacity,cancellation)){
            String available=all.next(),wanted;while((wanted=part.next())!=null){cancellation.run();while(available!=null&&available.compareTo(wanted)<0)available=all.next();if(!wanted.equals(available))throw new IOException("Original mapped read ID/multiplicity is absent from the entire declared FASTQ cohort");rows++;available=all.next();}
        }
        return Map.of("complete_rows",a.rows(),"selected_rows",rows,"duplicate_multiplicities_checked",true,"original_identifiers_rewritten",false);
    }
}
