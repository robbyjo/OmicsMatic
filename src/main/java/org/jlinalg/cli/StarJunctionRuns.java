/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;

/** External merge with bounded fan-in. Compress consecutive batches before processing the next level. */
final class StarJunctionRuns {
    static final int FAN_IN = 32;
    private final Path directory;
    private final int limit;
    private final List<String> names;
    private final boolean lexical;
    private final Comparator<Row> order;
    private final List<Row> buffer = new ArrayList<>();
    private final List<List<Run>> levels = new ArrayList<>();
    private int spills;

    /** Sample ranges of consecutive partial sums must be disjoint, even across spills. */
    static final class Row {
        final int contig, start, end, strand, motif, annotated;
        int first, last, observed = 1, supporting, qualifying, overhang;
        long unique, multi, eligible;
        String text;

        Row(int contig, int start, int end, int strand, int motif, int annotated,
            int sample, long unique, long multi, int overhang) {
            this.contig=contig; this.start=start; this.end=end; this.strand=strand;
            this.motif=motif; this.annotated=annotated; first=last=sample;
            this.unique=unique; this.multi=multi; this.overhang=overhang;
        }

        String four(List<String> names) {
            return names.get(contig)+"\t"+start+"\t"+end+"\t"+strand;
        }

        String six(List<String> names) {
            if (text==null) text=four(names)+"\t"+motif+"\t"+annotated;
            return text;
        }

        void include(Row b,List<String> names) throws IOException {
            if (b.first<=last)
                throw new IOException("Duplicate junction within input "+b.first+" at "+four(names));
            if (b.motif!=motif || b.annotated!=annotated)
                throw new IOException("Conflicting motif or annotation at "+four(names)
                        +". Check the reference and annotation used for input "+b.first);
            last=b.last;
            unique=Math.addExact(unique,b.unique);
            multi=Math.addExact(multi,b.multi);
            eligible=Math.addExact(eligible,b.eligible);
            overhang=Math.max(overhang,b.overhang);
            observed=Math.addExact(observed,b.observed);
            supporting=Math.addExact(supporting,b.supporting);
            qualifying=Math.addExact(qualifying,b.qualifying);
        }

        void write(DataOutputStream out) throws IOException {
            out.writeInt(contig); out.writeInt(start); out.writeInt(end);
            out.writeByte(strand); out.writeByte(motif); out.writeByte(annotated);
            out.writeInt(first); out.writeInt(last); out.writeInt(observed);
            out.writeInt(supporting); out.writeInt(qualifying); out.writeInt(overhang);
            out.writeLong(unique); out.writeLong(multi); out.writeLong(eligible);
        }

        static Row read(DataInputStream in) throws IOException {
            var row=new Row(in.readInt(),in.readInt(),in.readInt(),in.readUnsignedByte(),
                    in.readUnsignedByte(),in.readUnsignedByte(),in.readInt(),0,0,0);
            row.last=in.readInt(); row.observed=in.readInt(); row.supporting=in.readInt();
            row.qualifying=in.readInt(); row.overhang=in.readInt(); row.unique=in.readLong();
            row.multi=in.readLong(); row.eligible=in.readLong();
            return row;
        }
    }

    private static final Comparator<Row> COORDINATE = Comparator.comparingInt((Row r)->r.contig)
            .thenComparingInt(r->r.start).thenComparingInt(r->r.end).thenComparingInt(r->r.strand);

    StarJunctionRuns(Path directory,int limit,List<String> names,boolean lexical) {
        this.directory=directory; this.limit=limit; this.names=names; this.lexical=lexical;
        // Valid Unicode code point order equals LC_ALL=C on well-formed UTF-8.
        order=lexical ? (a,b)->utf8Order(a.six(names),b.six(names)) : COORDINATE;
    }

    private static int utf8Order(String a,String b) {
        for (int i=0;i<Math.min(a.length(),b.length());) {
            int ac=a.codePointAt(i),bc=b.codePointAt(i);
            if (ac!=bc) return Integer.compare(ac,bc);
            i+=Character.charCount(ac);
        }
        return Integer.compare(a.length(),b.length());
    }

    int spills() { return spills; }

    void add(Row row) throws IOException {
        if (buffer.size()==limit) flush();
        buffer.add(row);
    }

    interface Sink { void accept(Row row) throws IOException; }
    private record Run(Path path,long count) {}

    /** Order by sample within each key so a repeated row cannot inflate support across batches. */
    private final class Collapse {
        final Sink sink;
        Row prior;
        Collapse(Sink sink) { this.sink=sink; }
        void accept(Row row) throws IOException {
            if (prior!=null && !lexical && COORDINATE.compare(prior,row)==0) {
                prior.include(row,names);
            } else {
                finish();
                prior=row;
            }
        }
        void finish() throws IOException {
            if (prior!=null) sink.accept(prior);
        }
    }

    private void sorted(Sink sink) throws IOException {
        buffer.sort(order.thenComparingInt(r->r.first));
        var collapse=new Collapse(sink);
        for (Row row:buffer) collapse.accept(row);
        collapse.finish();
        buffer.clear();
    }

    private static final class Cursor implements Closeable {
        final DataInputStream in;
        long left;
        Row current;
        Cursor(Run run) throws IOException {
            left=run.count();
            InputStream file=Files.newInputStream(run.path());
            try { in=new DataInputStream(new BufferedInputStream(new GZIPInputStream(file,65536))); }
            catch (IOException ex) { file.close(); throw ex; }
        }
        boolean advance() throws IOException {
            if (left==0) {
                if (in.read()!=-1) throw new IOException("Extra data in temporary STAR run");
                return false;
            }
            current=Row.read(in);
            left--;
            return true;
        }
        public void close() throws IOException { in.close(); }
    }

    private void merge(List<Run> runs,Sink sink) throws IOException {
        var open=new ArrayList<Cursor>();
        var heap=new PriorityQueue<Cursor>(Comparator.comparing((Cursor c)->c.current,
                order.thenComparingInt(r->r.first)));
        var collapse=new Collapse(sink);
        try {
            for (Run r:runs) {
                var c=new Cursor(r);
                open.add(c);
                if (c.advance()) heap.add(c);
            }
            while (!heap.isEmpty()) {
                var c=heap.remove();
                collapse.accept(c.current);
                if (c.advance()) heap.add(c);
            }
            collapse.finish();
        } finally {
            IOException failure=null;
            for (Cursor c:open) try { c.close(); } catch (IOException ex) { failure=ex; }
            if (failure!=null) throw failure;
        }
        for (Run run:runs) Files.delete(run.path());
    }

    private Run write(List<Run> inputs) throws IOException {
        Path target=Files.createTempFile(directory,"junctions-",".gz");
        long[] count={0};
        try (var file=Files.newOutputStream(target);
             var stream=new DataOutputStream(new BufferedOutputStream(new GZIPOutputStream(file,65536)))) {
            Sink sink=r->{ r.write(stream); count[0]++; };
            if (inputs==null) sorted(sink); else merge(inputs,sink);
        }
        spills++;
        return new Run(target,count[0]);
    }

    private void flush() throws IOException {
        Run run=write(null);
        for (int level=0;;level++) {
            if (level==levels.size()) levels.add(new ArrayList<>());
            List<Run> at=levels.get(level);
            at.add(run);
            if (at.size()<FAN_IN) break;
            run=write(at);
            at.clear();
        }
    }

    void finish(Sink sink) throws IOException {
        if (levels.isEmpty()) { sorted(sink); return; }
        if (!buffer.isEmpty()) flush();
        // Keep runs over consecutive sample ranges together at each level.
        Run carry=null;
        for (List<Run> at:levels) {
            if (carry!=null) at.add(carry);
            carry=at.isEmpty()?null:at.size()==1?at.get(0):write(at);
        }
        if (carry!=null) merge(List.of(carry),sink);
    }
}
