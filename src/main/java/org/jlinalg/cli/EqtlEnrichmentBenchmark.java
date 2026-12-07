/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static org.jlinalg.cli.EqtlEnrichmentNative.*;
import static org.jlinalg.cli.EqtlEnrichmentIntervals.Locus;

/** Variant-level enrichment and variant–gene recall against precomputed human annotation scores. */
final class EqtlEnrichmentBenchmark {
    private record Group(String tissue,String sample) { }
    private record Pair(Locus locus,String gene) { }
    private record HitScore(Pair pair,double score) { }
    private record Annotation(String sample,String gene,double score,String line) { }
    private static final int ALL=30000;
    private static final class Denominator {
        final Set<Locus> loci=new HashSet<>();
        final Set<Pair> pairs=new HashSet<>();
        void add(Pair pair) {loci.add(pair.locus); pairs.add(pair);}
    }
    private static final class Hits {
        final Map<Locus,Double> loci=new HashMap<>();
        final Map<Pair,Double> pairs=new HashMap<>(), correct=new HashMap<>();
        final Map<Integer,BinHits> byDistance=new HashMap<>();
        final Set<HitScore> scores=new HashSet<>();
        double[] locusScores,pairScores,correctScores;
        void finish() {
            locusScores=sorted(loci); pairScores=sorted(pairs); correctScores=sorted(correct);
            loci.clear(); pairs.clear(); correct.clear();
        }
    }
    private static final class BinHits {
        final Set<String> ids=new HashSet<>();
        final Set<Pair> pairs=new HashSet<>(), correct=new HashSet<>();
    }
    /** The source gates the compressed BED intersection at 100 bytes. Stop measuring after that. */
    private static final class SizeGate implements Closeable {
        final ByteArrayOutputStream bytes=new ByteArrayOutputStream();
        final GZIPOutputStream gzip;
        boolean large;
        SizeGate() throws IOException { gzip=new GZIPOutputStream(bytes); }
        void add(String variant,String prediction) {
            if(large) return;
            try {
                gzip.write((variant+"\t"+prediction+"\n").getBytes(StandardCharsets.UTF_8));
                if(bytes.size()>100) {large=true; gzip.close();}
            } catch(IOException e) {throw new UncheckedIOException(e);}
        }
        int size() {return large?101:bytes.size();}
        @Override public void close() throws IOException {gzip.close();}
    }
    private static final class Sample {
        final SizeGate gate;
        final String name;
        final Map<String,Double> common=new HashMap<>();
        boolean hasCommonHit;
        double[] commonScores;
        Sample(String name) throws IOException {this.name=name;gate=new SizeGate();}
    }
    private final Map<String,String> opts;
    private final List<Integer> distances;
    private final double fixed,z;
    private final boolean autoSpan;
    private final String method;
    private final Map<Group,Integer> matching=new LinkedHashMap<>();
    private final Map<Group,Hits> hits=new LinkedHashMap<>();
    private final Map<String,Map<Integer,Denominator>> totals=new LinkedHashMap<>();
    private final Map<String,Sample> samples=new LinkedHashMap<>();
    private final EqtlEnrichmentIntervals<Annotation> annotations=new EqtlEnrichmentIntervals<>();
    private long nCommon;
    EqtlEnrichmentBenchmark(Map<String,String> opts) {
        this.opts=opts; distances=bins(opts); fixed=FollowupSupport.number(opts,"threshold",0);
        z=z(opts); method=FollowupSupport.required(opts,"method");
        autoSpan=!opts.containsKey("thresholds") && !FollowupSupport.bool(opts,"binary",false);
    }

    private static double[] sorted(Map<?,Double> map) {return map.values().stream().mapToDouble(Double::doubleValue).sorted().toArray();}
    private static int atLeast(double[] a,double threshold) {
        if(a==null) return 0;
        int lo=0,hi=a.length;
        while(lo<hi) {int mid=(lo+hi)>>>1; if(a[mid]<threshold) lo=mid+1; else hi=mid;}
        return a.length-lo;
    }

    void run(Path dest,Map<String,Object> manifest) throws IOException {
        try {
            try(var r=FollowupSupport.textReader(input(opts,"map"))) {
                var h=header(r.readLine(),"tissue","biosample"); String line;
                while((line=r.readLine())!=null) {
                    String[] row=fields(line); Group g=new Group(col(row,h,"tissue"),col(row,h,"biosample"));
                    matching.merge(g,1,Integer::sum);
                }
            }
            if(matching.isEmpty()) throw new IllegalArgumentException("No tissue–biosample matches in --map");
            Map<String,String> geneNames=new HashMap<>();
            EqtlEnrichmentIntervals.bed(input(opts,"predictions"),6,(line,row)->{
                var sample=samples.get(row[3]);
                if(sample==null) {sample=new Sample(row[3]); samples.put(sample.name,sample);}
                String gene=geneNames.computeIfAbsent(row[4],k->k);
                annotations.add(Locus.from(row),new Annotation(sample.name,gene,FollowupSupport.finite(row[5],"score"),line));
            });
            for(Group g:matching.keySet()) if(!samples.containsKey(g.sample)) samples.put(g.sample,new Sample(g.sample));
            annotations.finish();
            EqtlEnrichmentIntervals.bed(input(opts,"variants"),8,this::variant);
            if(totals.isEmpty()) throw new IllegalArgumentException("No prepared eQTL rows");
            EqtlEnrichmentIntervals.bed(input(opts,"background"),4,(line,row)->{
                nCommon++; annotations.overlaps(Locus.from(row),a->{
                    Sample s=samples.get(a.sample);
                    // Both upstream common-variant readers consume the first physical hit as a header.
                    if(s.hasCommonHit) s.common.merge(row[3],a.score,Math::max);
                    s.hasCommonHit=true;
                });
            });
        } finally {for(Sample s:samples.values()) s.gate.close();}
        for(var e:samples.entrySet()) {
            Sample s=e.getValue();
            if(!s.hasCommonHit) throw new IllegalArgumentException("No background intersection for "+e.getKey()
                    +". The original table reader requires a header row; verify assembly and biosample inputs");
            s.commonScores=sorted(s.common); s.common.clear();
        }
        for(Hits h:hits.values()) h.finish();
        List<Double> thresholds=span();
        try(var w=Files.newBufferedWriter(dest.resolve("thresholds.tsv"))) {
            for(double t:thresholds) w.write(num(t)+"\n");
        }
        writeResults(dest,thresholds);
        manifest.put("method",method); manifest.put("background_rows",nCommon);
        manifest.put("thresholds",thresholds.size()); manifest.put("tissues",totals.size()); manifest.put("biosamples",samples.size());
        var small=new ArrayList<String>();
        samples.forEach((n,s)->{if(s.gate.size()<=100) small.add(n+" ("+s.gate.size()+" bytes)");});
        if(!small.isEmpty()) Files.writeString(dest.resolve("WARNINGS.md"),"The source's compressed-intersection cutoff affected "
                +String.join(", ",small)+". Check whether sparse overlap is expected for these inputs.\n");
    }

    private void variant(String line,String[] row) {
        Locus loc=Locus.from(row); Pair pair=new Pair(loc,row[4]); String tissue=row[5];
        int bin=Integer.parseInt(row[7]);
        if(bin!=0 && !distances.contains(bin)) throw new IllegalArgumentException("Unknown prepared distance bin "+bin+"; supply its --distances bounds");
        Map<Integer,Denominator> t=totals.computeIfAbsent(tissue,k->new HashMap<>());
        t.computeIfAbsent(ALL,k->new Denominator()).add(pair);
        if(bin!=ALL) t.computeIfAbsent(bin,k->new Denominator()).add(pair);
        annotations.overlaps(loc,a->{
            Group g=new Group(tissue,a.sample); boolean correct=pair.gene.equals(a.gene);
            samples.get(a.sample).gate.add(line,a.line);
            Hits h=hits.computeIfAbsent(g,k->new Hits());
            h.loci.merge(loc,a.score,Math::max); h.pairs.merge(pair,a.score,Math::max);
            if(correct) {
                h.correct.merge(pair,a.score,Math::max);
                if(autoSpan && matching.containsKey(g)) h.scores.add(new HitScore(pair,a.score));
            }
            var all=h.byDistance.computeIfAbsent(ALL,k->new BinHits());
            all.ids.add(row[3]);
            if(a.score>=fixed) {
                all.pairs.add(pair); if(correct) all.correct.add(pair);
                if(bin!=ALL) {
                    var specific=h.byDistance.computeIfAbsent(bin,k->new BinHits());
                    specific.ids.add(row[3]); specific.pairs.add(pair); if(correct) specific.correct.add(pair);
                }
            }
        });
    }

    private List<Double> span() throws IOException {
        if(opts.containsKey("thresholds")) {
            TreeSet<Double> th=new TreeSet<>();
            try(var r=FollowupSupport.textReader(input(opts,"thresholds"))) {
                for(String line;(line=r.readLine())!=null;) th.add(FollowupSupport.finite(line.strip(),"threshold"));
            }
            if(th.isEmpty()) throw new IllegalArgumentException("Empty threshold list");
            return List.copyOf(th);
        }
        if(!autoSpan) return List.of(0.0,1.0);
        int target=FollowupSupport.integer(opts,"steps",20,2,10000);
        var scores=new ArrayList<Double>();
        matching.forEach((g,mult)->{
            Hits h=hits.get(g);
            if(h!=null && samples.get(g.sample).gate.size()>100)
                for(int i=0;i<mult;i++) for(HitScore ps:h.scores) scores.add(ps.score);
        });
        if(scores.isEmpty()) throw new IllegalArgumentException("No matched correct-gene scores for a threshold span. Check the tissue map or supply --thresholds");
        scores.sort(Double::compare); int unique=new HashSet<>(scores).size();
        TreeSet<Double> values=new TreeSet<>();
        int steps=target;
        do {
            values.clear(); values.add(fixed);
            for(int i=0;i<steps;i++) {
                double index=(scores.size()-1)*(i*(1.0/(steps-1)));
                if(i==steps-1) index=scores.size()-1;
                int low=(int)index; double h=index-low;
                values.add(h==0?scores.get(low):(1-h)*scores.get(low)+h*scores.get(low+1));
            }
            steps++;
        } while(values.size()<target && steps<=unique);
        double first=scores.get(0),last=scores.get(scores.size()-1);
        for(int i=0;i<target;i++) values.add(i==target-1?last:first+i*((last-first)/(target-1)));
        // read.table reads the values after R write.table serializes them to 15 significant digits.
        return values.stream().map(v->serializedScore(v).doubleValue()).distinct().toList();
    }

    private record Counts(double x,double n,double bgHit,double bg,double ov,double link,double pairs) {
        Counts plus(Counts b) {return new Counts(x+b.x,n+b.n,bgHit+b.bgHit,bg+b.bg,ov+b.ov,link+b.link,pairs+b.pairs);}
    }
    private record Result(String sample,String tissue,String axis,Counts counts) { }
    private static final List<String> ENR=List.of("nVariantsOverlappingEnhancers","nVariantsGTExTissue",
            "nCommonVariantsOverlappingEnhancers","nCommonVariants","enrichment","CI_enr_low","CI_enr_high","SE_log_enr","p_adjust_enr");
    private static final List<String> RECALL=List.of("nVariantGenePairsOverlappingEnhancers",
            "nVariantsOverlappingEnhancersCorrectGene","total.variants","recall.total","recall.linking","correctGene.ifOverlap");

    private void writeResults(Path dir,List<Double> thresholds) throws IOException {
        try(var enr=Files.newBufferedWriter(dir.resolve("enrichment.tsv")); var rec=Files.newBufferedWriter(dir.resolve("recall.tsv"));
                var de=Files.newBufferedWriter(dir.resolve("distance-enrichment.tsv")); var dr=Files.newBufferedWriter(dir.resolve("distance-recall.tsv"))) {
            for(var w:List.of(enr,rec,de,dr)) {
                var axis=(w==enr || w==rec)?"threshold":"distance_min\tdistance_max";
                w.write("Biosample\tGTExTissue\t"+axis+"\t"+String.join("\t",(w==enr || w==de)?ENR:RECALL)+"\tmethod\n");
            }
            List<Result> family=new ArrayList<>();
            for(double threshold:thresholds) {
                Counts pooled=null;
                for(var sample:samples.entrySet()) for(var t:totals.entrySet()) {
                    Group g=new Group(t.getKey(),sample.getKey()); Hits h=hits.get(g);
                    var den=t.getValue().get(ALL); Sample s=sample.getValue();
                    boolean valid=h!=null && s.gate.size()>=100;
                    Counts c=new Counts(valid?atLeast(h.locusScores,threshold):0,den.loci.size(),atLeast(s.commonScores,threshold),
                            nCommon,valid?atLeast(h.pairScores,threshold):0,valid?atLeast(h.correctScores,threshold):0,den.pairs.size());
                    family.add(new Result(g.sample,g.tissue,num(threshold),c));
                    if(matching.containsKey(g)) pooled=pooled==null?c:pooled.plus(c);
                }
                if(pooled!=null) family.add(new Result("all_matches","all_matches",num(threshold),pooled));
            }
            writeFamily(family,enr,rec);
            int prev=0;
            for(int d:distances) {
                family.clear();
                for(var sample:samples.entrySet()) for(var t:totals.entrySet()) {
                    Group g=new Group(t.getKey(),sample.getKey()); Hits h=hits.get(g);
                    BinHits b=h==null?null:h.byDistance.get(d); Denominator den=t.getValue().get(d);
                    Sample s=sample.getValue(); boolean valid=b!=null && s.gate.size()>=100;
                    boolean recallValid=b!=null && s.gate.size()>100;
                    Counts c=new Counts(valid?b.ids.size():0,den==null?0:den.loci.size(),s.commonScores.length,nCommon,
                            recallValid?b.pairs.size():0,recallValid?b.correct.size():0,den==null?Double.NaN:den.pairs.size());
                    family.add(new Result(g.sample,g.tissue,(d==ALL?0:prev)+"\t"+d,c));
                }
                writeFamily(family,de,dr); prev=d;
            }
        }
    }

    private void writeFamily(List<Result> rows,Writer enr,Writer rec) throws IOException {
        List<GwasE2gMetrics.Enrichment> estimates=new ArrayList<>(rows.size()); int tests=0;
        for(Result row:rows) {
            Counts c=row.counts;
            var stat=GwasE2gMetrics.enrichment(c.x,c.n,c.bgHit,c.bg,z); estimates.add(stat);
            if(!Double.isNaN(stat.p())) tests++;
        }
        for(int i=0;i<rows.size();i++) {
            Result r=rows.get(i); Counts c=r.counts; var m=estimates.get(i);
            String prefix=r.sample+"\t"+r.tissue+"\t"+r.axis+"\t";
            enr.write(prefix+String.join("\t",integer(c.x),integer(c.n),integer(c.bgHit),integer(c.bg),
                    num(m.ratio()),num(m.low()),num(m.high()),num(m.se()),num(Math.min(1,tests*m.p())),method)+"\n");
            rec.write(prefix+String.join("\t",integer(c.ov),integer(c.link),integer(c.pairs),
                    num(c.ov/c.pairs),num(c.link/c.pairs),num(c.link/c.ov),method)+"\n");
        }
    }
    private static String integer(double n) {return Double.isNaN(n)?"NA":Long.toString((long)n);}
}
