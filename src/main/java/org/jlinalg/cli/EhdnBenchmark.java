/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.EhdnIntervals.*;
import static org.jlinalg.cli.ExpansionHunterCli.*;

final class EhdnBenchmark {
    private EhdnBenchmark() {}
    private record Truth(String id,Span span,String motif,String canonical,int order) {}
    static String canonical(String motif) throws IOException {
        String seq=motif.toUpperCase(Locale.ROOT);
        if(seq.isEmpty()) throw new IOException("Empty repeat motif");
        var reverse=new StringBuilder();
        for(int i=seq.length()-1;i>=0;i--) reverse.append(switch(seq.charAt(i)) {
            case 'A' -> 'T';case 'C' -> 'G';case 'G' -> 'C';case 'T' -> 'A';case 'N','W','S' -> seq.charAt(i);
            case 'R' -> 'Y';case 'Y' -> 'R';case 'M' -> 'K';case 'K' -> 'M';
            case 'B' -> 'V';case 'V' -> 'B';case 'D' -> 'H';case 'H' -> 'D';
            default -> throw new IOException("Unsupported base in repeat motif "+motif);
        });
        String best=seq;
        for(String orientation:List.of(seq,reverse.toString())) {
            for(int i=0;i<seq.length();i++) {
                String rotation=orientation.substring(i)+orientation.substring(0,i);
                if(rotation.compareTo(best)<0) best=rotation;
            }
        }
        return best;
    }
    private static List<Truth> loadTruth(Path path) throws IOException {
        List<Truth> rows=new ArrayList<>();Set<String> ids=new HashSet<>();
        try(var in=FollowupSupport.textReader(path)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f=line.strip().split("\\s+");
                if(f.length<4) throw new IOException("Expected truth BED with motif in column four");
                var span=new Span(f[0],coord(f[1]),coord(f[2]));
                int ordinal=rows.size()+1;String id=f.length>=5?f[4]:String.valueOf(ordinal);
                if(!ids.add(id)) throw new IOException("Duplicate truth ID "+id);
                rows.add(new Truth(id,span,f[3],canonical(f[3]),ordinal));
            }
        }
        return rows;
    }
    private static boolean excluded(String chrom) {
        return chrom.startsWith("chrUn_") || chrom.endsWith("_random") || chrom.endsWith("_alt")
                || chrom.endsWith("chrM") || chrom.endsWith("chrY");
    }
    static void run(Map<String,String> opt,Path work,Map<String,Object> meta,List<String> warnings) throws IOException {
        Path calls=input(opt,"loci",meta);var truth=loadTruth(input(opt,"truth",meta));
        var confidence=opt.containsKey("confidence")?index(beds(input(opt,"confidence",meta),false,false),false):null;
        int window=FollowupSupport.integer(opt,"window",600,0,Integer.MAX_VALUE);
        var truthIndex=new HashMap<String,Index<Truth>>();
        for(Truth t:truth) {
            Span s=t.span;
            long first=(long)s.start()+1-window, last=(long)s.end()+window-1;
            if(last>=first) truthIndex.computeIfAbsent(t.canonical,k->new Index<>()).put(s.chrom(),clamp(first),clamp(last),t);
        }
        int[] hits=new int[truth.size()];long read=0,eligible=0,called=0,pairs=0;
        try(var in=FollowupSupport.textReader(calls);var pair=Files.newBufferedWriter(work.resolve("matches.tsv"));
            var callOut=Files.newBufferedWriter(work.resolve("calls.tsv"));var truthOut=Files.newBufferedWriter(work.resolve("truth.tsv"));
            var summary=Files.newBufferedWriter(work.resolve("summary.tsv"))) {
            var h=header(in.readLine(),"contig","start","end","motif","num_anc_irrs","norm_num_anc_irrs","het_str_size");
            if(!Collections.disjoint(h,List.of("call_id","canonical_motif","status","matched_truth")))
                throw new IOException("Call table already contains benchmark output columns");
            callOut.write(String.join("\t",h)+"\tcall_id\tcanonical_motif\tstatus\tmatched_truth\n");
            write(pair,"call_id","truth_id","contig","call_start","call_end","truth_start0","truth_end0","call_motif","truth_motif","distance");
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);read++;
                if(f.length!=h.size()) throw new IOException("Invalid call row "+read);
                String chrom=f[h.indexOf("contig")], motif=f[h.indexOf("motif")], key=canonical(motif);
                int start=coord(f[h.indexOf("start")]),end=coord(f[h.indexOf("end")]);
                if(end<=start) throw new IOException("Expected a nonempty EHdn call at row "+read);
                String status;int matches=0;
                if(excluded(chrom)) status="EXCLUDED_CONTIG";
                else if(confidence!=null && !confidence.hasContig(chrom))
                    throw new IOException("Confidence BED is missing call contig "+chrom+". Check the reference assembly and contig names");
                else if(confidence!=null && confidence.get(chrom,(long)start-window,(long)end+window-1).isEmpty())
                    status="OUTSIDE_CONFIDENCE";
                else {
                    eligible++;
                    var index=truthIndex.get(key);
                    List<Truth> matching=index==null?List.of():index.get(chrom,start,end);
                    if(matching.size()>1) matching.sort(Comparator.comparingInt(Truth::order));
                    for(Truth t:matching) {
                        Span s=t.span;long distance=Math.max(0L,Math.max((long)s.start()+1-end,(long)start-s.end()));
                        write(pair,read,t.id,chrom,start,end,s.start(),s.end(),motif,t.motif,distance);
                        hits[t.order-1]++;pairs++;matches++;
                    }
                    status=matches==0?"UNMATCHED":"MATCHED";if(matches>0) called++;
                }
                callOut.write(line+"\t");write(callOut,read,key,status,matches);
            }
            write(truthOut,"truth_id","contig","start0","end0","motif","canonical_motif","status","matched_calls");
            int detected=0;
            for(Truth t:truth) {
                int n=hits[t.order-1];if(n>0) detected++;
                write(truthOut,t.id,t.span.chrom(),t.span.start(),t.span.end(),t.motif,t.canonical,n>0?"MATCHED":"UNMATCHED",n);
            }
            write(summary,"calls","eligible_calls","matched_calls","truth","matched_truth","matched_pairs","window");
            write(summary,read,eligible,called,truth.size(),detected,pairs,window);
        }
        if(pairs==0) warnings.add("No matching call–truth pairs. Check assembly, interval conventions, motifs and search window.");
    }
}
