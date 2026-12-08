/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.util.IntervalTree;
import static org.jlinalg.cli.ExpansionHunterCli.*;

final class EhdnIntervals {
    private EhdnIntervals() {}
    record Span(String chrom,int start,int end) {
        Span {
            if(chrom.isBlank() || start<0 || end<start) throw new IllegalArgumentException("Invalid genomic interval "+chrom+" "+start+" "+end);
        }
        static Span parse(String text) throws IOException {
            int colon=text.lastIndexOf(':'),dash=text.indexOf('-',colon+1);
            if(colon<1 || dash<colon+2) throw new IOException("Invalid EHdn region "+text);
            return new Span(text.substring(0,colon),coord(text.substring(colon+1,dash)),coord(text.substring(dash+1)));
        }
    }
    record Bed(Span span,String label,int ordinal) {}
    static int coord(String s) throws IOException {return Math.toIntExact(count(s,"coordinate"));}
    // The tree uses closed endpoints; each caller explicitly converts its own coordinate convention.
    static final class Index<T> {
        private final Map<String,IntervalTree<List<T>>> trees=new HashMap<>();
        void put(String chrom,int first,int last,T record) {
            if(last<first) return;
            var tree=trees.computeIfAbsent(chrom,k->new IntervalTree<>());
            var node=tree.find(first,last);
            if(node==null) tree.put(first,last,new ArrayList<>(List.of(record)));
            else node.getValue().add(record);
        }
        List<T> get(String chrom,long first,long last) {
            var result=new ArrayList<T>();
            var tree=trees.get(chrom);
            if(tree!=null && last>=first && first<=Integer.MAX_VALUE && last>=Integer.MIN_VALUE)
                tree.overlappers(clamp(first),clamp(last)).forEachRemaining(node->result.addAll(node.getValue()));
            return result;
        }
        boolean hasContig(String chrom) {return trees.containsKey(chrom);}
    }
    static int clamp(long n) {return (int)Math.max(Integer.MIN_VALUE,Math.min(Integer.MAX_VALUE,n));}
    static List<Bed> beds(Path path,boolean labels,boolean allowEmpty) throws IOException {
        var rows=new ArrayList<Bed>();
        try(var in=FollowupSupport.textReader(path)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f=line.strip().split("\\s+");
                if(f.length<(labels?4:3)) throw new IOException("Expected "+(labels?"four":"three")+" BED columns at row "+(rows.size()+1));
                Span span=new Span(f[0],coord(f[1]),coord(f[2]));
                if(!allowEmpty && span.start==span.end) throw new IOException("Empty BED interval at "+line);
                rows.add(new Bed(span,f.length>=4?f[3]:".",rows.size()+1));
            }
        }
        return rows;
    }
    static Index<Bed> index(List<Bed> beds,boolean includeRightEndpoint) {
        var index=new Index<Bed>();
        for(Bed b:beds) index.put(b.span.chrom,b.span.start,b.span.end-(includeRightEndpoint?0:1),b);
        return index;
    }
    static void intersect(Map<String,String> opt,Path work,Map<String,Object> meta,List<String> warnings) throws IOException {
        Path candidates=input(opt,"candidates",meta),segments=input(opt,"segments",meta);
        var rows=beds(segments,true,false);var intervals=index(rows,false);
        long seen=0,matched=0,pairs=0;
        try(var in=FollowupSupport.textReader(candidates);var out=Files.newBufferedWriter(work.resolve("overlaps.tsv"));
            var summary=Files.newBufferedWriter(work.resolve("summary.tsv"))) {
            var names=header(in.readLine(),"start","end","motif");
            int chrom=names.contains("chrom")?names.indexOf("chrom"):names.indexOf("contig");
            if(chrom<0 || !Collections.disjoint(names,List.of("segment_label","segment_start","segment_end","overlap_bases")))
                throw new IOException("Supply chrom or contig and reserve segment output columns");
            out.write(String.join("\t",names)+"\tsegment_label\tsegment_start\tsegment_end\toverlap_bases\n");
            for(String line;(line=in.readLine())!=null;) {
                String[] fields=line.split("\t",-1);seen++;
                if(fields.length!=names.size()) throw new IOException("Candidate row width at "+seen);
                Span candidate=new Span(fields[chrom],coord(fields[names.indexOf("start")]),coord(fields[names.indexOf("end")]));
                var hits=intervals.get(candidate.chrom,candidate.start,(long)candidate.end-1);
                if(!hits.isEmpty()) matched++;
                hits.sort(Comparator.comparingInt(Bed::ordinal));
                for(Bed hit:hits) {
                    int overlap=Math.min(candidate.end,hit.span.end)-Math.max(candidate.start,hit.span.start);
                    out.write(line+"\t");write(out,hit.label,hit.span.start,hit.span.end,overlap);pairs++;
                }
            }
            write(summary,"candidates","segments","candidates_matched","overlaps");write(summary,seen,rows.size(),matched,pairs);
        }
        if(pairs==0) warnings.add("No candidate intersects a segment. Verify assembly, contig names and BED coordinates.");
    }
}
