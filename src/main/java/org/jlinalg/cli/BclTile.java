/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Classic per-cycle BCLs, a version 3 filter, and LOCS or CLOCS cluster coordinates. */
final class BclTile implements AutoCloseable {
    static final int BLOCK=4096;
    private final List<DataInputStream> opened=new ArrayList<>();
    private final List<BclCbcl.Decoder> packed=new ArrayList<>();
    final long[] xy=new long[BLOCK];
    final boolean[] passing=new boolean[BLOCK];
    final List<DataInputStream> cycles=new ArrayList<>();
    final byte[][] calls;
    DataInputStream filter,positions;
    int clusters, bins, bin=-1, left;
    boolean compact;
    BclTile(int cycles){calls=new byte[cycles][BLOCK];}

    static BclTile open(BclRun run,BclRun.Tile tile,boolean allowMissingFilter,Map<Path,String> hashes,BclCbcl cbcl) throws IOException {
        BclTile t=new BclTile(run.cycles());
        try {
            String stem="s_"+tile.lane()+"_"+tile.number();
            Path lane=run.lane(tile);
            boolean isCbcl=!cbcl.blocks(lane.resolve("C1.1"),hashes).isEmpty();
            boolean hasPfOnly=false;
            int rawExpected=-1,pfExpected=-1;
            for(int i=1;i<=run.cycles();i++) {
                Path base=lane.resolve("C"+i+".1").resolve(stem+".bcl");
                if(isCbcl) {
                    var block=cbcl.blocks(base.getParent(),hashes).get(tile.number());
                    if(block==null) throw new IOException("Missing CBCL tile at "+base.getParent());
                    int expected=block.pfOnly()?pfExpected:rawExpected;
                    if(expected>=0 && expected!=block.clusters()) throw new IOException("Inconsistent CBCL cluster count at "+base.getParent());
                    if(block.pfOnly()){hasPfOnly=true;pfExpected=block.clusters();}
                    else {rawExpected=block.clusters();t.clusters=rawExpected;}
                    t.packed.add(new BclCbcl.Decoder(block));
                    continue;
                }
                DataInputStream f=t.openFile(select(base,true),hashes);
                int count=le(f);
                if(count<0 || (i>1 && count!=t.clusters)) throw new IOException("BCL cluster count differs at "+base);
                t.clusters=count;t.cycles.add(f);
            }
            Path f=select(lane.resolve(stem+".filter"),false);
            if(f!=null) {
                t.filter=t.openFile(f,hashes);
                int zero=le(t.filter),version=le(t.filter),raw=le(t.filter);
                if(zero!=0 || version!=3 || raw<0 || raw<pfExpected || (rawExpected>=0 && raw!=rawExpected) || (!isCbcl && raw!=t.clusters)) throw new IOException("Invalid v3 filter header or cluster count: "+f);
                t.clusters=raw;
            } else if(!allowMissingFilter || hasPfOnly) throw new IOException("Missing filter for "+stem+". PF-only CBCL requires its original filter. For other known filter-free inputs, set --assume-pass true explicitly.");
            Path dir=run.root().resolve("Data/Intensities").resolve(BclRun.laneName(tile.lane()));
            Path loc=select(dir.resolve(stem+".locs"),false),cloc=select(dir.resolve(stem+".clocs"),false);
            if(isCbcl && loc==null && cloc==null) loc=select(dir.getParent().resolve("s.locs"),false);
            if((loc==null)==(cloc==null)) throw new IOException("Expected exactly one per-tile LOCS or CLOCS file: "+stem);
            t.compact=cloc!=null;t.positions=t.openFile(t.compact?cloc:loc,hashes);
            if(t.compact) {
                if(t.positions.readUnsignedByte()!=1 || (t.bins=le(t.positions))<=0) throw new IOException("Invalid CLOCS header");
            } else if(le(t.positions)!=1 || Float.intBitsToFloat(le(t.positions))!=1f || le(t.positions)!=t.clusters)
                throw new IOException("Invalid LOCS header or cluster count");
            return t;
        } catch(IOException|RuntimeException e){t.close();throw e;}
    }
    static Path select(Path path,boolean required) throws IOException {
        Path gz=Path.of(path+".gz");
        if(Files.isRegularFile(path) && Files.isRegularFile(gz)) throw new IOException("Both compressed and uncompressed copies present: "+path);
        if(Files.isRegularFile(path)) return path;
        if(Files.isRegularFile(gz)) return gz;
        if(required) throw new IOException("Missing base-call file: "+path);
        return null;
    }
    DataInputStream openFile(Path p,Map<Path,String> hashes) throws IOException {
        hashes.put(p,FollowupSupport.hash(p));
        InputStream raw=new BufferedInputStream(Files.newInputStream(p),65536);
        try {
            if (p.toString().endsWith(".bgzf")) {
                var bgzf = new htsjdk.samtools.util.BlockCompressedInputStream(raw);
                bgzf.setCheckCrcs(true);
                raw = bgzf;
            } else if(p.toString().endsWith(".gz")) raw=new GZIPInputStream(raw,32768);
            var stream=new DataInputStream(raw);opened.add(stream);return stream;
        } catch(IOException e){raw.close();throw e;}
    }
    void readBlock(int size) throws IOException {
        for(int c=0;c<size;c++){xy[c]=coordinate();passing[c]=pass();}
        for(int i=0;i<packed.size();i++){
            var decoder=packed.get(i);
            for(int c=0;c<size;c++) if(!decoder.block.pfOnly() || passing[c]) calls[i][c]=decoder.next();
        }
        for(int i=0;i<cycles.size();i++) cycles.get(i).readFully(calls[i],0,size);
    }
    boolean pass() throws IOException {
        if(filter==null) return true;
        return switch(filter.readUnsignedByte()){case 0->false;case 1->true;default->throw new IOException("Invalid cluster filter flag");};
    }
    long coordinate() throws IOException {
        int x,y;
        if(compact) {
            while(left==0) {
                if(++bin>=bins) throw new IOException("Too few clusters in CLOCS");
                left=positions.readUnsignedByte();
            }
            x=1000+(bin%82)*250+positions.readUnsignedByte();
            y=1000+(bin/82)*250+positions.readUnsignedByte();left--;
        } else {
            x=coordinateFloat(positions);y=coordinateFloat(positions);
        }
        return ((long)x<<32) | (y&0xffffffffL);
    }
    private static int coordinateFloat(DataInputStream f) throws IOException {
        float pos=Float.intBitsToFloat(le(f));
        if(!Float.isFinite(pos)) throw new IOException("Nonfinite cluster position");
        // A float intermediate can move a position just below a half-unit onto the tie.
        return Math.toIntExact(Math.round(10.0*pos+1000.0));
    }
    void verifyEnd() throws IOException {
        for(var decoder:packed) decoder.verifyEnd();
        if(compact) {
            if(left!=0) throw new IOException("Too many clusters in CLOCS");
            while(++bin<bins) if(positions.readUnsignedByte()!=0) throw new IOException("Unexpected additional CLOCS clusters");
        }
        for(DataInputStream in:opened) if(in.read()!=-1) throw new IOException("Trailing BCL, filter or position data");
    }
    static int le(DataInputStream in) throws IOException {return Integer.reverseBytes(in.readInt());}
    public void close() throws IOException {
        IOException failure=null;
        for(var d:packed) try{d.close();}catch(IOException e){if(failure==null)failure=e;else failure.addSuppressed(e);}
        for(var f:opened) try{f.close();}catch(IOException e){if(failure==null)failure=e;else failure.addSuppressed(e);}
        if(failure!=null)throw failure;
    }
}
