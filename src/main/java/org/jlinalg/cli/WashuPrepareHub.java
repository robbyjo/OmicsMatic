/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import htsjdk.samtools.BinningIndexContent;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.SortingCollection;
import htsjdk.tribble.Feature;
import htsjdk.tribble.index.tabix.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Prepare a local WashU hub from ordinary, compressed, or unsorted BED tracks. */
final class WashuPrepareHub {
    private WashuPrepareHub() {}
    private record BedRow(String chrom,int start,int end,long order,String line) {}
    private record Position(String getContig,int getStart,int getEnd) implements Feature {}

    static Map<String,Object> run(Map<String,String> opts,Path products) throws IOException {
        String genome=WashuRegion.genome(FollowupSupport.required(opts,"genome"));
        var selection=WashuTracks.select(opts,genome,true);
        Path tmp=Files.createTempDirectory(products,".bed-sort-");
        var hub=new JsonArray();var inputs=new ArrayList<Map<String,Object>>();
        try {
            for(var track:selection.tracks()) {
                String name=String.format(Locale.ROOT,"track-%03d.bed.gz",hub.size()+1);
                String digest=FollowupSupport.hash(track.path());
                long rows=prepare(track,products.resolve(name),tmp);
                if(!digest.equals(FollowupSupport.hash(track.path()))) throw new IOException("Input changed: "+track.path());
                JsonObject config=track.config().deepCopy();
                for(String key:List.of("url","indexUrl","files")) config.remove(key);
                config.addProperty("filename",name);config.addProperty("genome",genome);
                hub.add(config);
                inputs.add(Map.of("track",track.name(),"type",track.type(),"path",track.path().toString(),
                    "source_sha256",digest,"rows",rows,"filename",name));
            }
        } finally { FollowupSupport.removeTree(tmp); }
        try(var out=Files.newBufferedWriter(products.resolve("hub.config.json"))) {
            new GsonBuilder().setPrettyPrinting().create().toJson(hub,out);out.newLine();
        }
        return Map.of("genome",genome,"tracks",inputs,"warnings",selection.warnings());
    }

    private static long prepare(WashuTracks.Track track,Path dest,Path tmp) throws IOException {
        var order=Comparator.comparing(BedRow::chrom).thenComparingInt(BedRow::start).thenComparingInt(BedRow::end).thenComparingLong(BedRow::order);
        var rows=SortingCollection.newInstance(BedRow.class,new Codec(),order,120000,tmp);
        rows.setDestructiveIteration(true);
        long count=0;
        try {
            try(var reader=WashuTracks.reader(track.path())) {
                String line;
                for(long n=1;(line=reader.readLine())!=null;n++) {
                    if(WashuTracks.header(line)) continue;
                    try {
                        BedRow row=parse(line,n);
                        if(!track.type().equals("bed") && line.split("\t",4).length<4)
                            throw new IllegalArgumentException("Expected at least four tab-separated fields for "+track.type());
                        rows.add(row);count++;
                    } catch(IllegalArgumentException e) { throw new IOException(track.path()+" line "+n+". "+e.getMessage(),e); }
                }
            }
            rows.doneAdding();
            var creator=new TabixIndexCreator(TabixFormat.BED);
            TabixIndex index;
            try(var out=new BlockCompressedOutputStream(dest.toFile());var it=rows.iterator()) {
                while(it.hasNext()) {
                    BedRow row=it.next();
                    int start=Math.min(row.start()+1,1<<29);
                    creator.addFeature(new Position(row.chrom(),start,Math.max(row.end(),start)),out.getFilePointer());
                    out.write(row.line().getBytes(StandardCharsets.UTF_8));out.write('\n');
                }
                index=count==0 ? new TabixIndex(TabixFormat.BED,List.of(),new BinningIndexContent[0])
                    : (TabixIndex)creator.finalizeIndex(out.getFilePointer());
            }
            index.write(Path.of(dest+".tbi"));
            return count;
        } finally { rows.cleanup(); }
    }

    private static BedRow parse(String line,long number) {
        String[] f=line.split("\t",4);
        if(f.length<3 || f[0].isBlank()) throw new IllegalArgumentException("Expected a chromosome and BED coordinates");
        int start=Integer.parseInt(f[1]), end=Integer.parseInt(f[2]);
        if(start<0 || end<start || end>(1<<29)) throw new IllegalArgumentException("BED coordinates exceed the TBI interval range");
        return new BedRow(f[0],start,end,number,line);
    }

    private static final class Codec implements SortingCollection.Codec<BedRow> {
        DataInputStream in; DataOutputStream out;
        public Codec clone() { return new Codec(); }
        public void setInputStream(InputStream stream) { in=new DataInputStream(stream); }
        public void setOutputStream(OutputStream stream) { out=new DataOutputStream(stream); }
        public void encode(BedRow row) {
            try {
                byte[] b=row.line().getBytes(StandardCharsets.UTF_8);
                out.writeInt(b.length);out.writeLong(row.order());out.write(b);
            } catch(IOException e) { throw new UncheckedIOException(e); }
        }
        public BedRow decode() {
            try {
                int length;
                try { length=in.readInt(); } catch(EOFException e) { return null; }
                if(length<0) throw new IOException("Invalid temporary BED record length");
                long order=in.readLong();byte[] data=in.readNBytes(length);
                if(data.length!=length) throw new EOFException("Incomplete temporary BED record");
                return parse(new String(data,StandardCharsets.UTF_8),order);
            } catch(IOException e) { throw new UncheckedIOException(e); }
        }
    }
}