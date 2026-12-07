/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.Consumer;

/** Chromosome-local overlap queries on zero-based, half-open BED coordinates. */
final class EqtlEnrichmentIntervals<T> {
    record Locus(String chr,int start,int end) {
        static Locus from(String[] row) {
            int start=Integer.parseInt(row[1]), end=Integer.parseInt(row[2]);
            if(row[0].isEmpty() || start<0 || end<=start)
                throw new IllegalArgumentException("Expected nonempty BED interval: "+String.join("\t",row));
            return new Locus(row[0],start,end);
        }
    }
    private record Entry<T>(int start,int end,T value) { }
    private static final class Chromosome<T> {
        final List<Entry<T>> entries=new ArrayList<>();
        int[] prefixEnd;
        void finish() {
            entries.sort(Comparator.comparingInt(Entry<T>::start));
            prefixEnd=new int[entries.size()];
            int max=0;
            for(int i=0;i<entries.size();i++) {max=Math.max(max,entries.get(i).end); prefixEnd[i]=max;}
        }
        void overlaps(Locus q,Consumer<T> action) {
            int lo=0, hi=entries.size();
            while(lo<hi) {int mid=(lo+hi)>>>1; if(prefixEnd[mid]<=q.start) lo=mid+1; else hi=mid;}
            for(int i=lo;i<entries.size();i++) {
                Entry<T> e=entries.get(i);
                if(e.start>=q.end) break;
                if(e.end>q.start) action.accept(e.value);
            }
        }
    }
    private final Map<String,Chromosome<T>> byChr=new HashMap<>();
    void add(Locus loc,T value) {
        byChr.computeIfAbsent(loc.chr,k->new Chromosome<>()).entries.add(new Entry<>(loc.start,loc.end,value));
    }
    void finish() { byChr.values().forEach(Chromosome::finish); }
    void overlaps(Locus loc,Consumer<T> action) {
        Chromosome<T> chr=byChr.get(loc.chr); if(chr!=null) chr.overlaps(loc,action);
    }
    interface RowReader {void accept(String line,String[] row) throws IOException;}
    static void bed(Path path,int columns,RowReader callback) throws IOException {
        read(path,columns,false,callback);
    }
    static void bedPrefix(Path path,int columns,RowReader callback) throws IOException {
        read(path,columns,true,callback);
    }
    private static void read(Path path,int columns,boolean allowTrailing,RowReader callback) throws IOException {
        long number=0;
        try(var reader=FollowupSupport.textReader(path)) {
            for(String line;(line=reader.readLine())!=null;) {
                number++; if(line.isBlank() || line.startsWith("#")) continue;
                String[] row=EqtlEnrichmentNative.fields(line);
                if(row.length<columns || (!allowTrailing && row.length!=columns))
                    throw new IllegalArgumentException("Expected "+(allowTrailing?"at least ":"")+columns+" BED columns, found "+row.length);
                for (int i=0;i<columns;i++) if(row[i].isEmpty()) throw new IllegalArgumentException("Empty BED field");
                callback.accept(line,row);
            }
        } catch(IllegalArgumentException e) {
            throw new IllegalArgumentException(path+" line "+number+": "+e.getMessage(),e);
        }
    }
}
