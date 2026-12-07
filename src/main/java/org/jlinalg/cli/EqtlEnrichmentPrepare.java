/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.EqtlEnrichmentNative.*;
import static org.jlinalg.cli.EqtlEnrichmentIntervals.Locus;

/** Prepare annotated, aligned BED tracks for retrospective eQTL enrichment analysis. */
final class EqtlEnrichmentPrepare {
    private EqtlEnrichmentPrepare() { }
    private static final Set<String> DISTAL=Set.of("ABC","AllPeaks","Other","OtherIntron");
    private static final String[] EQTL={"chr","start","end","varID_hg38","gene_hgnc","tissue","pip"};
    private record Record(Locus loc,String text) { }
    private interface Sink {void write(Record r) throws IOException;}

    /** Stable chromosome/start sort, with bounded row buffering for whole-genome backgrounds. */
    private static final class BedSort {
        final Comparator<Record> order;
        final ArrayList<Record> rows=new ArrayList<>();
        final ArrayList<Path> runs=new ArrayList<>();
        final Path temp;
        BedSort(Path temp,Map<String,Integer> chromOrder) {
            this.temp=temp;
            order=Comparator.<Record>comparingInt(r->chromOrder.getOrDefault(r.loc.chr(),Integer.MAX_VALUE))
                    .thenComparing(r->r.loc.chr()).thenComparingInt(r->r.loc.start());
        }
        void add(Record r) throws IOException {rows.add(r); if(rows.size()>=100_000) spill();}
        private void spill() throws IOException {
            rows.sort(order);
            Path run=Files.createTempFile(temp,"sort-",".tsv");
            try(var w=Files.newBufferedWriter(run)) {for(Record r:rows) {w.write(r.text);w.write('\n');}}
            runs.add(run); rows.clear();
        }
        private record Cursor(int run,Record current) { }
        void drain(Sink sink) throws IOException {
            if(runs.isEmpty()) {rows.sort(order); for(Record r:rows) sink.write(r); rows.clear();return;}
            if(!rows.isEmpty()) spill();
            var readers=new ArrayList<BufferedReader>();
            var queue=new PriorityQueue<Cursor>(Comparator.comparing(Cursor::current,order).thenComparingInt(Cursor::run));
            try {
                for(Path p:runs) {
                    readers.add(Files.newBufferedReader(p)); advance(readers,readers.size()-1,queue);
                }
                while(!queue.isEmpty()) {Cursor c=queue.remove();sink.write(c.current);advance(readers,c.run,queue);}
            } finally {for(var r:readers) r.close(); for(Path p:runs) Files.deleteIfExists(p); runs.clear();}
        }
        void advance(List<BufferedReader> readers,int idx,Queue<Cursor> queue) throws IOException {
            String line=readers.get(idx).readLine(); if(line!=null) queue.add(new Cursor(idx,new Record(Locus.from(fields(line)),line)));
        }
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest) throws IOException {
        double cut=FollowupSupport.number(opts,"pip",0.5);
        if(cut<0 || cut>1) throw new IllegalArgumentException("--pip must be in [0,1]");
        var bins=bins(opts); var tss=new HashMap<String,DoubleSummaryStatistics>();
        EqtlEnrichmentIntervals.bed(input(opts,"tss"),6,(line,row)->{
            Locus l=Locus.from(row);
            tss.computeIfAbsent(row[3],k->new DoubleSummaryStatistics()).accept((l.start()+(double)l.end())/2);
        });
        var partition=new EqtlEnrichmentIntervals<Boolean>();
        EqtlEnrichmentIntervals.bedPrefix(input(opts,"partition"),4,(line,row)->{
            if(DISTAL.contains(row[3])) partition.add(Locus.from(row),true);
        });
        partition.finish();
        var chrOrder=new LinkedHashMap<String,Integer>();
        if(opts.containsKey("chrom-sizes")) {
            try(var r=FollowupSupport.textReader(input(opts,"chrom-sizes"))) {
                for(String line;(line=r.readLine())!=null;) {
                    String[] f=fields(line); if(f.length<2 || Long.parseLong(f[1])<=0 || chrOrder.put(f[0],chrOrder.size())!=null)
                        throw new IllegalArgumentException("Invalid chromosome sizes row: "+line);
                }
            }
        }
        var sort=new BedSort(dir,chrOrder);
        long[] counts=new long[3];
        try(var reader=FollowupSupport.textReader(input(opts,"eqtls"))) {
            var h=header(reader.readLine(),EQTL); String line;
            while((line=reader.readLine())!=null) {
                String[] row=fields(line), subset=new String[EQTL.length];
                for(int i=0;i<EQTL.length;i++) subset[i]=col(row,h,EQTL[i]);
                double pip=FollowupSupport.finite(subset[6],"PIP");
                if(pip<0 || pip>1) throw new IllegalArgumentException("PIP outside [0,1]: "+subset[6]);
                if(pip>=cut) sort.add(new Record(Locus.from(subset),String.join("\t",subset)));
            }
        }
        try(var w=Files.newBufferedWriter(dir.resolve("variants.bed"))) {
            String[] previous={null};
            sort.drain(r->{
                if(r.text.equals(previous[0])) return;
                previous[0]=r.text; var f=fields(r.text);
                var center=tss.get(f[4]); if(center==null) return;
                double distance=Math.abs(center.getAverage()-r.loc.start()); int bin=0;
                if(distance>0) for(int limit:bins) if(distance<=1000.0*limit) {bin=limit;break;}
                f[6]=decimal(Double.parseDouble(f[6]));
                String line=String.join("\t",f)+"\t"+bin+"\n";
                counts[0]+=emitPartition(w,partition,r.loc,line);
            });
        }
        EqtlEnrichmentIntervals.bed(input(opts,"background"),4,(line,row)->sort.add(new Record(Locus.from(row),line)));
        try(var w=Files.newBufferedWriter(dir.resolve("background.bed"))) {
            sort.drain(r->counts[1]+=emitPartition(w,partition,r.loc,r.text+"\n"));
        }
        Path index=input(opts,"predictions-manifest").toAbsolutePath(); var hashes=new TreeMap<String,String>();
        try(var reader=FollowupSupport.textReader(index)) {
            var h=header(reader.readLine(),"biosample","path","score_column","invert");
            for(String line;(line=reader.readLine())!=null;) {
                var row=fields(line); String sample=col(row,h,"biosample"), field=col(row,h,"score_column");
                Path path=index.getParent().resolve(col(row,h,"path")).normalize();
                if(hashes.putIfAbsent(sample,FollowupSupport.hash(path))!=null) throw new IllegalArgumentException("Duplicate manifest biosample "+sample);
                String invert=col(row,h,"invert").toLowerCase(Locale.ROOT);
                if(!Set.of("true","false").contains(invert)) throw new IllegalArgumentException("Expected true or false for invert in "+sample);
                try(var pred=FollowupSupport.textReader(path)) {
                    var ph=header(pred.readLine(),"chr","start","end","TargetGene",field);
                    for(String s;(s=pred.readLine())!=null;) {
                        var f=fields(s); String gene=col(f,ph,"TargetGene"); if(!tss.containsKey(gene)) continue;
                        double score=FollowupSupport.finite(col(f,ph,field),field);
                        if(invert.equals("true")) score=-score;
                        String[] bed={col(f,ph,"chr"),col(f,ph,"start"),col(f,ph,"end"),sample,gene,decimal(score)};
                        sort.add(new Record(Locus.from(bed),String.join("\t",bed)));
                    }
                }
            }
        }
        try(var w=Files.newBufferedWriter(dir.resolve("predictions.bed"))) {
            sort.drain(r->{w.write(r.text+"\n");counts[2]++;});
        }
        manifest.put("prediction_sha256",hashes); manifest.put("variant_rows",counts[0]);
        manifest.put("background_rows",counts[1]);manifest.put("prediction_rows",counts[2]);
        if(Arrays.stream(counts).anyMatch(c->c==0))
            Files.writeString(dir.resolve("WARNINGS.md"),"An output BED is empty. Verify input assembly, PIP cutoff, distal class labels, and exact gene symbols before benchmarking.\n");
    }
    private static String decimal(double x) {
        if(x==0) return "0";
        return serializedScore(x).stripTrailingZeros().toPlainString();
    }
    private static int emitPartition(Writer w,EqtlEnrichmentIntervals<Boolean> regions,Locus loc,String text) throws IOException {
        int[] times={0}; regions.overlaps(loc,v->times[0]++);
        for(int i=0;i<times[0];i++) w.write(text);
        return times[0];
    }
}
