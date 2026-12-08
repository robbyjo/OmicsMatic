/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Path;
import java.util.Map;
import java.util.TreeMap;

/** Stream sorted one-based single-sample iCounts records while holding only active pileup tiles. */
final class AngsdCountsWriter implements AutoCloseable {
    private static final int SHIFT=12,SIZE=1<<SHIFT,MASK=SIZE-1;
    private final TreeMap<Integer,int[]> tiles=new TreeMap<>();
    private final BlockCompressedOutputStream stream;
    private final ByteBuffer row=ByteBuffer.allocate(20).order(ByteOrder.LITTLE_ENDIAN);
    private final int minDepth,maxDepth;
    private int cachedTile=-1;
    private int[] cached;
    long sites,bases,depthFiltered;

    AngsdCountsWriter(Path path,int minDepth,int maxDepth) throws IOException {
        stream=new BlockCompressedOutputStream(path.toFile());
        this.minDepth=minDepth;this.maxDepth=maxDepth;
    }

    void add(int pos,int allele) {
        int zero=pos-1,tile=zero>>>SHIFT;
        if(cachedTile!=tile) {
            cached=tiles.computeIfAbsent(tile,k->new int[4*SIZE]);
            cachedTile=tile;
        }
        int index=((zero&MASK)<<2)+allele;
        cached[index]=Math.incrementExact(cached[index]);
    }
    void flushBefore(int oneBasedStart) throws IOException {
        int next=(oneBasedStart-1)>>>SHIFT;
        while(!tiles.isEmpty() && tiles.firstKey()<next) write(tiles.pollFirstEntry());
    }
    void finish() throws IOException {
        while(!tiles.isEmpty()) write(tiles.pollFirstEntry());
    }
    private void write(Map.Entry<Integer,int[]> entry) throws IOException {
        int tile=entry.getKey();int[] counts=entry.getValue();
        if(tile==cachedTile) {cachedTile=-1;cached=null;}
        for(int i=0;i<SIZE;i++) {
            int j=i<<2;long depth=(long)counts[j]+counts[j+1]+counts[j+2]+counts[j+3];
            if(depth==0) continue;
            if(depth<minDepth || depth>maxDepth) {depthFiltered++;continue;}
            row.clear();row.putInt((tile<<SHIFT)+i+1);
            for(int allele=0;allele<4;allele++) row.putInt(counts[j+allele]);
            stream.write(row.array());sites++;bases+=depth;
        }
    }
    @Override public void close() throws IOException {stream.close();}
}
