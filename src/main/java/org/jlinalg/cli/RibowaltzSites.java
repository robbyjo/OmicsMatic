/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.RiboWaltzOffsets.Read;

final class RibowaltzSites implements AutoCloseable {
    private record Site(String sample,String transcript,int five,int three,int length,int start,int stop,int position) {
        String region() { return stop==0 ? "NA" : position<start ? "5utr" : position>stop ? "3utr" : "cds"; }
        int fromStart() { return stop==0 ? 0 : position-start; }
        int fromStop() { return stop==0 ? 0 : position-stop; }
    }
    private static final Map<String,String> LABELS=Map.of("5utr","5' UTR","cds","CDS","3utr","3' UTR","NA","NA");
    private final Map<String,SampleFrames> frames=new LinkedHashMap<>();
    private final Path directory, scratch;
    private final SortingCollection<Site> sites;
    private final Map<String,Integer> sampleOrder;
    long unannotated, frameIneligible, removed, retained;
    private static final class SampleFrames {
        final NavigableMap<Integer,Map<String,long[]>> byLength=new TreeMap<>();
        final Map<String,long[]> byRegion=new HashMap<>();
        void add(int length,String region,int frame) {
            byLength.computeIfAbsent(length,k->new HashMap<>()).computeIfAbsent(region,k->new long[3])[frame]++;
            byRegion.computeIfAbsent(region,k->new long[3])[frame]++;
        }
    }

    RibowaltzSites(Path dir,Collection<String> samples,boolean writeSites) throws IOException {
        directory=dir;
        scratch=dir.resolve("site-sort");
        sampleOrder=new HashMap<>();
        for (String sample:samples) {
            sampleOrder.put(sample,sampleOrder.size());
            frames.put(sample,new SampleFrames());
        }
        sites=writeSites ? SortingCollection.newInstance(Site.class,new Codec(),
            Comparator.<Site>comparingInt(s->sampleOrder.get(s.sample())).thenComparing(Site::transcript)
                .thenComparingInt(Site::five).thenComparingInt(Site::three),250000,Files.createDirectory(scratch)) : null;
    }

    void add(Read read,int corrected3,RibowaltzInput.Transcript tx) {
        var s=new Site(read.sample(),read.transcript(),read.end5(),read.end3(),read.length(),
            read.cdsStart(),read.cdsStop(),read.end3()-corrected3);
        retained++;
        if (sites!=null) sites.add(s);
        if (tx==null) unannotated++;
        else if (!tx.frameEligible()) frameIneligible++;
        else frames.get(read.sample()).add(s.length(),s.region(),Math.floorMod(s.fromStart(),3));
    }

    void write(List<String> warnings) throws IOException {
        if (sites!=null) {
            sites.doneAdding();
            try (var t=VariantScoreAnalysis.output(directory,"sites.tsv","sample","transcript","end5","psite","end3",
                    "length","cds_start","cds_stop","psite_from_start","psite_from_stop","psite_region","asite","esite");
                 var iter=sites.iterator()) {
                while (iter.hasNext()) {
                    var s=iter.next();
                    t.printRecord(s.sample(),s.transcript(),s.five(),s.position(),s.three(),s.length(),s.start(),s.stop(),
                        s.fromStart(),s.fromStop(),s.region(),(long)s.position()+3,(long)s.position()-3);
                }
            }
        }
        if (removed>0) warnings.add("Removed "+removed+" retained-length footprints with offsets too near an end, following psite_info. Check corrected offsets in offsets.tsv or the --offsets input.");
        if (unannotated>0) warnings.add(unannotated+" footprints lacked transcript annotation for frame counts. Check identifier versions.");
        try (var byLength=VariantScoreAnalysis.output(directory,"frames.tsv","sample","length","region","frame","count","scaled_count");
             var byRegion=VariantScoreAnalysis.output(directory,"region-frames.tsv","sample","region","frame","count","scaled_count")) {
            // The upstream cl=100 multi-sample table spans the full range across eligible samples.
            var bounds=new IntSummaryStatistics();
            for (var sample:frames.values()) {
                if (!sample.byLength.isEmpty()) {
                    bounds.accept(sample.byLength.firstKey());
                    bounds.accept(sample.byLength.lastKey());
                }
            }
            for (var entry:frames.entrySet()) {
                String sample=entry.getKey();
                var data=entry.getValue();
                if (data.byLength.isEmpty()) {
                    warnings.add("No frame-eligible footprint for "+sample+". Check offsets and transcript annotations. Both UTRs must be positive and the CDS a positive multiple of three.");
                    continue;
                }
                for (String region:List.of("5utr","cds","3utr","NA")) {
                    if (data.byRegion.containsKey(region)) frameRows(byRegion,sample,null,region,data.byRegion.get(region));
                }
                for (long n=bounds.getMin();n<=bounds.getMax();n++) {
                    Map<String,long[]> slice=data.byLength.getOrDefault((int)n,Map.of());
                    for (String region:List.of("5utr","cds","3utr","NA")) {
                        if (data.byRegion.containsKey(region)) frameRows(byLength,sample,(int)n,region,slice.get(region));
                    }
                }
            }
        }
    }

    private static void frameRows(VariantScoreAnalysis.TableWriter t,String sample,Integer length,String region,long[] values) throws IOException {
        long total=values==null?0:values[0]+values[1]+values[2];
        for (int frame=0;frame<3;frame++) {
            long count=values==null?0:values[frame];
            double pct=total==0?0:(double)count/total*100;
            if (length==null) t.printRecord(sample,LABELS.get(region),frame,count,pct);
            else t.printRecord(sample,length,LABELS.get(region),frame,count,pct);
        }
    }

    @Override public void close() throws IOException {
        if (sites!=null) {
            sites.cleanup();
            FollowupSupport.removeTree(scratch);
        }
    }

    private static final class Codec implements SortingCollection.Codec<Site> {
        private DataInputStream in;
        private DataOutputStream out;
        public void setInputStream(InputStream stream) {in=new DataInputStream(stream);}
        public void setOutputStream(OutputStream stream) {out=new DataOutputStream(stream);}
        public Codec clone() {return new Codec();}
        public void encode(Site s) {
            try {
                out.writeByte(1);out.writeUTF(s.sample());out.writeUTF(s.transcript());
                out.writeInt(s.five());out.writeInt(s.three());out.writeInt(s.length());
                out.writeInt(s.start());out.writeInt(s.stop());out.writeInt(s.position());
            } catch(IOException e) {throw new UncheckedIOException(e);}
        }
        public Site decode() {
            try {
                if (in.read()==-1) return null;
                return new Site(in.readUTF(),in.readUTF(),in.readInt(),in.readInt(),in.readInt(),in.readInt(),in.readInt(),in.readInt());
            } catch(IOException e) {throw new UncheckedIOException(e);}
        }
    }
}
