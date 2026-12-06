/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class WashuStates {
    private WashuStates() {}
    record Hit(long start,long end,String state,String name,String color) {}
    record Query(int id,WashuRegion interval) {}
    /** Handles broad and nested query intervals, including repeated queries at the same locus. */
    private static final class ChromQueries {
        final List<Query> sorted=new ArrayList<>();
        long[] prefixEnd;
        void prepare() {
            sorted.sort(Comparator.comparingLong(q->q.interval().start()));
            prefixEnd=new long[sorted.size()];
            long end=0;
            for(int i=0;i<sorted.size();i++) prefixEnd[i]=end=Math.max(end,sorted.get(i).interval().end());
        }
        void collect(Hit h,List<List<Hit>> target) {
            int lo=0,hi=sorted.size();
            while(lo<hi) {
                int mid=(lo+hi)>>>1;
                if(prefixEnd[mid]<=h.start()) lo=mid+1; else hi=mid;
            }
            for(int i=lo;i<sorted.size() && sorted.get(i).interval().start()<h.end();i++) {
                Query q=sorted.get(i); if(q.interval().end()>h.start()) target.get(q.id()).add(h);
            }
        }
    }

    static Map<String,Object> run(Map<String,String> opts,Path products) throws IOException {
        String genome=WashuRegion.genome(FollowupSupport.required(opts,"genome"));
        List<WashuRegion.Locus> loci=WashuRegion.loci(opts);
        List<WashuRegion.Locus> markers=opts.containsKey("markers") ? WashuRegion.readBed(WashuCli.file(opts,"markers")) : List.of();
        var selection=WashuTracks.select(opts,genome);
        var byChrom=new LinkedHashMap<String,ChromQueries>();
        for(int i=0;i<loci.size();i++) {
            WashuRegion r=loci.get(i).region();
            byChrom.computeIfAbsent(r.chrom(),key->new ChromQueries()).sorted.add(new Query(i,r));
        }
        byChrom.values().forEach(ChromQueries::prepare);
        long matches=0,empty=0;
        var trackSources=new ArrayList<Map<String,Object>>();
        var warnings=new ArrayList<>(selection.warnings());
        try(var states=Files.newBufferedWriter(products.resolve("states.tsv"));
            var cov=Files.newBufferedWriter(products.resolve("coverage.tsv"));
            var markerTable=markers.isEmpty() ? null : Files.newBufferedWriter(products.resolve("markers.tsv"));
            var view=new WashuStateView(products.resolve("view.html"),genome,loci,markers)) {
            states.write("query_id\ttrack\tchrom\tquery_start\tquery_end\tfeature_start\tfeature_end\toverlap_start\toverlap_end\tstate\tstate_name\tcolor\ttrack_index\tquery_index\n");
            cov.write("query_id\ttrack\tchrom\tquery_start\tquery_end\tfeature_rows\tcovered_bp\tuncovered_bp\tsummed_overlap_bp\ttrack_index\tquery_index\n");
            if(markerTable!=null) markerTable.write("query_id\tmarker_id\ttrack\tchrom\tmarker_start\tmarker_end\tfeature_start\tfeature_end\tstate\tstate_name\ttrack_index\tquery_index\n");
            for(int t=0;t<selection.tracks().size();t++) {
                var track=selection.tracks().get(t);
                var hits=new ArrayList<List<Hit>>(loci.size());
                for(int i=0;i<loci.size();i++) hits.add(new ArrayList<>());
                Path index=Path.of(track.path()+".tbi");
                boolean indexed=Files.isRegularFile(index);
                String hash=FollowupSupport.hash(track.path());
                String indexHash=indexed ? FollowupSupport.hash(index) : "";
                if(indexed) indexed(track,byChrom,hits);
                else scan(track,byChrom,hits);
                if(!FollowupSupport.hash(track.path()).equals(hash) || indexed && !FollowupSupport.hash(index).equals(indexHash))
                    throw new IOException("Track or index changed while reading "+track.name());
                var source=new LinkedHashMap<String,Object>();
                source.put("track",track.name());source.put("type",track.type());source.put("path",track.path().toString());
                source.put("sha256",hash);source.put("access",indexed ? "tabix" : "stream");
                if(indexed) source.put("tbi_sha256",indexHash);
                trackSources.add(source);
                for(int i=0;i<loci.size();i++) {
                    var q=loci.get(i); var r=q.region(); var found=hits.get(i);
                    found.sort(Comparator.comparingLong(Hit::start).thenComparingLong(Hit::end));
                    String lead=q.name()+"\t"+track.name()+"\t"+r.chrom()+"\t"+r.start()+"\t"+r.end()+"\t";
                    long covered=0,sum=0,last=r.start();
                    for(Hit h:found) {
                        long a=Math.max(h.start(),r.start()),b=Math.min(h.end(),r.end());
                        sum=Math.addExact(sum,b-a);covered+=Math.max(0,b-Math.max(a,last));last=Math.max(last,b);
                        states.write(lead+h.start()+"\t"+h.end()+"\t"+a+"\t"+b+"\t"+h.state()+"\t"+h.name()+"\t"+h.color()+"\t"+t+"\t"+i+"\n");
                    }
                    cov.write(lead+found.size()+"\t"+covered+"\t"+(r.end()-r.start()-covered)+"\t"+sum+"\t"+t+"\t"+i+"\n");
                    if(markerTable!=null) mark(q,i,track,t,found,markers,markerTable);
                    matches+=found.size(); if(found.isEmpty()) empty++;
                }
                view.track(track.name(),hits);
            }
        }
        if(empty>0) warnings.add(empty+" query/track pairs have no overlapping feature. See coverage.tsv and check chromosome names and assembly when coverage was expected.");
        var report=new LinkedHashMap<String,Object>();
        report.put("genome",genome);report.put("coordinates","zero-based half-open");report.put("queries",loci.size());
        report.put("tracks",trackSources);report.put("feature_overlaps",matches);report.put("empty_query_tracks",empty);
        report.put("warnings",warnings);return report;
    }

    private static void indexed(WashuTracks.Track track,Map<String,ChromQueries> queries,List<List<Hit>> hits) throws IOException {
        try(var input=new TabixReader(track.path().toString())) {
            for(var entry:queries.entrySet()) {
                var q=entry.getValue();
                int tid=input.chr2tid(entry.getKey());
                if(tid<0) continue;
                int start=Math.toIntExact(q.sorted.get(0).interval().start()),end=Math.toIntExact(q.prefixEnd[q.prefixEnd.length-1]);
                var it=input.query(tid,start,end);
                if(it==null) continue;
                String line;
                while((line=it.next())!=null) accept(track,line,queries,hits);
            }
        }
    }

    private static void scan(WashuTracks.Track track,Map<String,ChromQueries> queries,List<List<Hit>> hits) throws IOException {
        try(var input=WashuTracks.reader(track.path())) {
            String line;
            for(long n=1;(line=input.readLine())!=null;n++)
                if(!WashuTracks.header(line)) {
                    try { accept(track,line,queries,hits); }
                    catch(IllegalArgumentException | IOException e) { throw new IOException(track.path()+" line "+n+". "+e.getMessage(),e); }
                }
        }
    }

    private static void accept(WashuTracks.Track t,String line,Map<String,ChromQueries> queries,List<List<Hit>> hits) throws IOException {
        int tab=line.indexOf('\t'); if(tab<0) throw new IOException("Expected tab-delimited BED coordinates");
        ChromQueries q=queries.get(line.substring(0,tab));
        if(q==null) return;
        String[] f=line.split("\t",7);
        boolean categorical=t.type().equals("categorical");
        if(f.length<(categorical ? 4 : 3)) throw new IOException("Missing "+(categorical ? "categorical BED4 state" : "BED3 interval"));
        long start=Long.parseLong(f[1]),end=Long.parseLong(f[2]);
        if(start>=0 && start==end) return;
        WashuRegion r=new WashuRegion(f[0],start,end);
        String state=f.length>3 ? f[3] : r.chrom()+":"+start+"-"+end;
        if(!categorical && state.equals(".")) state="";
        var style=categorical ? t.categories().get(state) : null;
        String color=categorical ? "blue" : f.length>5 && f[5].equals("-") ? t.reverseColor() : t.color();
        if(style!=null) color=style.color();
        q.collect(new Hit(r.start(),r.end(),WashuTracks.field(state),style==null ? state : style.label(),color),hits);
    }

    private static void mark(WashuRegion.Locus query,int qi,WashuTracks.Track t,int ti,List<Hit> hits,
                             List<WashuRegion.Locus> markers,Writer output) throws IOException {
        for(var marker:markers) {
            WashuRegion m=marker.region(), r=query.region();
            if(!r.overlaps(m)) continue;
            String prefix=query.name()+"\t"+marker.name()+"\t"+t.name()+"\t"+m.chrom()+"\t"+m.start()+"\t"+m.end()+"\t";
            boolean found=false;
            for(var h:hits) {
                if(h.start()>=Math.min(m.end(),r.end())) break;
                if(h.end()<=Math.max(m.start(),r.start())) continue;
                output.write(prefix+h.start()+"\t"+h.end()+"\t"+h.state()+"\t"+h.name()+"\t"+ti+"\t"+qi+"\n"); found=true;
            }
            if(!found) output.write(prefix+"\t\t\t\t"+ti+"\t"+qi+"\n");
        }
    }
}