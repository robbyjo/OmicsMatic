/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Bounded external aggregation of BGEF gene and occupied wholeExp records. */
final class SawNativeBins implements SawNative.ExpressionSink, AutoCloseable {
    private static final class Gene {
        final String id, name;
        long sourceMid;
        float e10;
        Gene(String id,String name) { this.id=id; this.name=name; }
    }
    private record Value(int gene,long coord,int mid,int exon,int n) { }
    private static final int BLOCK=250_000;
    private final List<Gene> genes=new ArrayList<>();
    private final Map<String,Integer> ids=new HashMap<>();
    private final Map<Long,int[]> currentCounts=new HashMap<>();
    private final Map<Long,int[]> wholeCounts=new HashMap<>();
    private final SortingCollection<Value> entries,whole;
    private final int bin;
    private final Path work;
    private long rows, offsetX, offsetY;
    private boolean exons;
    private int active=-1;
    private static final long U32=0xffff_ffffL;

    SawNativeBins(int bin,Path work) {
        this.bin=bin;
        this.work=work;
        var byGene=Comparator.comparingInt(Value::gene).thenComparingLong(Value::coord)
                .thenComparingLong(v->Integer.toUnsignedLong(v.mid())).thenComparingLong(v->Integer.toUnsignedLong(v.exon()));
        entries=SortingCollection.newInstance(Value.class,new Codec(),byGene,BLOCK,work);
        whole=SortingCollection.newInstance(Value.class,new Codec(),Comparator.comparingLong(Value::coord),BLOCK,work);
        entries.setDestructiveIteration(true);
        whole.setDestructiveIteration(true);
    }

    @Override public void header(long x,long y,boolean hasExon) {
        offsetX=x; offsetY=y; exons=hasExon;
    }

    @Override public void accept(String gene,String name,long x,long y,long mid,long exon) throws IOException {
        if (gene.isEmpty() || x<0 || x>Integer.MAX_VALUE || y<0 || y>Integer.MAX_VALUE ||
                mid<0 || mid>U32 || exon<0 || exon>U32)
            throw new IOException("Expected a gene ID, nonnegative int32 coordinates and uint32 counts at source row "+(rows+1));
        if (active<0 || !genes.get(active).id.equals(gene)) {
            flush(currentCounts,entries,active);
            Integer key=ids.get(gene);
            if (key==null) {
                key=genes.size();
                genes.add(new Gene(gene,name));
                ids.put(gene,key);
            }
            active=key;
        }
        if (!genes.get(active).name.equals(name)) throw new IOException("Conflicting names for GEM geneID "+gene);
        if (bin==100) genes.get(active).sourceMid=Math.addExact(genes.get(active).sourceMid,mid);
        long coord=(x/bin*bin)<<32 | (y/bin*bin);
        if (bin==1) {
            // The bin1 branch copies rows without reducing duplicate gene coordinates.
            entries.add(new Value(active,coord,(int)mid,(int)exon,1));
        } else {
            var sum=currentCounts.computeIfAbsent(coord,unused->new int[3]);
            sum[0]+=(int)mid; sum[1]+=(int)exon;
            if (currentCounts.size()>=BLOCK) flush(currentCounts,entries,active);
        }
        rows++;
    }

    private static void flush(Map<Long,int[]> sums,SortingCollection<Value> sorted,int gene) {
        for (var record:sums.entrySet()) {
            int[] values=record.getValue();
            sorted.add(new Value(gene,record.getKey(),values[0],values[1],values[2]));
        }
        sums.clear();
    }

    Map<String,Object> publish(Path out) throws IOException {
        if (rows==0) throw new IOException("No bin1 expression rows are available for binning.");
        flush(currentCounts,entries,active);
        entries.doneAdding();
        long expressionRows=0;
        List<Long> enrichment=new ArrayList<>();
        Path stat=out.resolve("gene-stats.tsv");
        try (var data=Files.newBufferedWriter(out.resolve("gene-expression.tsv"));
             var stats=bin==100 ? Files.newBufferedWriter(stat) : null;
             var it=entries.iterator()) {
            data.write("geneID\tgeneName\tx\ty\tMIDCount\tExonCount\n");
            if (stats!=null) stats.write("geneID\tMIDCount\tE10\n");
            Value v=it.hasNext()?it.next():null;
            while (v!=null) {
                int id=v.gene(); long xy=v.coord(); int mid=v.mid(), exon=v.exon();
                v=it.hasNext()?it.next():null;
                while (bin!=1 && v!=null && v.gene()==id && v.coord()==xy) {
                    mid+=v.mid(); exon+=v.exon(); v=it.hasNext()?it.next():null;
                }
                Gene gene=genes.get(id);
                long unsignedMid=Integer.toUnsignedLong(mid);
                data.write(gene.id); data.write('\t'); data.write(gene.name); data.write('\t');
                coord(data,xy); data.write('\t'); data.write(Long.toString(unsignedMid)); data.write('\t');
                if (exons) data.write(Integer.toUnsignedString(exon));
                data.write('\n'); expressionRows++;
                int[] total=wholeCounts.computeIfAbsent(xy,unused->new int[3]);
                total[0]+=mid; total[1]+=exon; total[2]++;
                if (wholeCounts.size()>=BLOCK) flush(wholeCounts,whole,0);
                if (stats!=null) {
                    enrichment.add(unsignedMid);
                    if (v==null || v.gene()!=id) {
                        enrichment.sort(Comparator.reverseOrder());
                        int tail=(int)(enrichment.size()*0.1);
                        long top=0;
                        for (int i=0;i<tail;i++) top+=enrichment.get(i);
                        gene.e10=(float)((double)top/gene.sourceMid*100);
                        enrichment.clear();
                    }
                }
            }
            if (stats!=null) {
                // Original stat/gene orders its stored uint32 totals, then the gene identifier.
                List<Gene> ranked=new ArrayList<>(genes);
                ranked.sort(Comparator.comparingLong((Gene g)->g.sourceMid&U32).reversed().thenComparing(g->g.id));
                for (Gene g:ranked) stats.write(g.id+"\t"+(g.sourceMid&U32)+"\t"+Float.toString(g.e10)+"\n");
            }
        }
        flush(wholeCounts,whole,0);
        whole.doneAdding();
        var histogram=new TreeMap<Long,Long>();
        long occupied=0;
        Path raw=work.resolve("whole-counts.bin");
        try (var stream=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(raw))); var it=whole.iterator()) {
            Value v=it.hasNext()?it.next():null;
            while (v!=null) {
                long xy=v.coord(); int mid=0,exon=0,n=0;
                do {
                    mid+=v.mid(); exon+=v.exon(); n+=v.n();
                    v=it.hasNext()?it.next():null;
                } while (v!=null && v.coord()==xy);
                if (bin==1) { mid &= 0xffff; exon &= 0xffff; }
                n &= 0xffff;
                if (n>0) { histogram.merge(Integer.toUnsignedLong(mid),1L,Long::sum); occupied++; }
                stream.writeLong(xy); stream.writeInt(mid); stream.writeInt(exon); stream.writeInt(n);
            }
        }
        long maxMid=sourceMaxMid(histogram,occupied);
        long storedMax=bin==1 || (maxMid>255 && maxMid<=65535) ? 65535 : maxMid<=255 ? 255 : U32;
        long sparseRows=0;
        try (var data=Files.newBufferedWriter(out.resolve("whole-expression.tsv"));
             var stream=new DataInputStream(new BufferedInputStream(Files.newInputStream(raw)))) {
            data.write("x\ty\tMIDCount\tgeneCount\tExonCount\n");
            while (true) {
                long xy;
                try { xy=stream.readLong(); } catch (EOFException end) { break; }
                long mid=Integer.toUnsignedLong(stream.readInt()), exon=Integer.toUnsignedLong(stream.readInt());
                int count=stream.readInt();
                if (mid==0 && count==0 && exon==0) continue;
                coord(data,xy);
                data.write('\t'); data.write(Long.toString(Math.min(mid,storedMax)));
                data.write('\t'); data.write(Integer.toString(count)); data.write('\t');
                if (exons) data.write(Long.toString(exon));
                data.write('\n'); sparseRows++;
            }
        }
        Map<String,Object> info=new LinkedHashMap<>();
        info.put("input_rows",rows); info.put("genes",genes.size()); info.put("bin_size",bin);
        info.put("expression_rows",expressionRows); info.put("occupied_whole_bins",occupied); info.put("whole_sparse_rows",sparseRows);
        info.put("input_offset_x",offsetX); info.put("input_offset_y",offsetY);
        info.put("whole_min_x",offsetX/bin*bin); info.put("whole_min_y",offsetY/bin*bin);
        info.put("whole_max_mid",maxMid); info.put("exon_counts_available",exons);
        return info;
    }

    private long sourceMaxMid(TreeMap<Long,Long> histogram,long occupied) throws IOException {
        if (histogram.isEmpty()) throw new IOException("No bins with nonzero stored gene count.");
        long ordinal=(long)(occupied*0.999);
        for (var e:histogram.entrySet()) {
            if (ordinal<e.getValue()) return e.getKey();
            ordinal-=e.getValue();
        }
        throw new IOException("Invalid wholeExp quantile");
    }

    private static void coord(Writer data,long xy) throws IOException {
        data.write(Long.toString(xy>>>32)); data.write('\t'); data.write(Long.toString(xy&U32));
    }

    @Override public void close() { entries.cleanup(); whole.cleanup(); }

    private static final class Codec implements SortingCollection.Codec<Value> {
        private DataInputStream in; private DataOutputStream out;
        @Override public void setInputStream(InputStream stream) { in=new DataInputStream(stream); }
        @Override public void setOutputStream(OutputStream stream) { out=new DataOutputStream(stream); }
        @Override public void encode(Value v) {
            try { out.writeInt(v.gene()); out.writeLong(v.coord()); out.writeInt(v.mid()); out.writeInt(v.exon()); out.writeInt(v.n()); }
            catch (IOException e) { throw new UncheckedIOException(e); }
        }
        @Override public Value decode() {
            try {
                int gene;
                try { gene=in.readInt(); } catch (EOFException done) { return null; }
                return new Value(gene,in.readLong(),in.readInt(),in.readInt(),in.readInt());
            } catch (IOException e) { throw new UncheckedIOException(e); }
        }
        @Override public Codec clone() { return new Codec(); }
    }
}
