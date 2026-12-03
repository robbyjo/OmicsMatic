/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.channels.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Version 1 CBCL surface files with two base bits and two binned quality bits. */
final class BclCbcl {
    record Block(Path file,long offset,int compressed,int clusters,boolean pfOnly,int[] qualities) {}
    final Map<Path,Map<Integer,Block>> directories=new HashMap<>();

    Map<Integer,Block> blocks(Path cycle,Map<Path,String> hashes) throws IOException {
        if(directories.containsKey(cycle)) return directories.get(cycle);
        Map<Integer,Block> blocks=new TreeMap<>();
        try(var paths=Files.list(cycle)){
            for(Path path:paths.filter(p->p.getFileName().toString().matches("L[0-9]{3}_[0-9]+\\.cbcl")).sorted().toList()){
                hashes.put(path,FollowupSupport.hash(path));
                parse(path,blocks);
            }
        }
        directories.put(cycle,blocks);
        return blocks;
    }
    private static void parse(Path path,Map<Integer,Block> blocks) throws IOException {
        try(var f=new DataInputStream(new BufferedInputStream(Files.newInputStream(path)))){
            int version=Short.toUnsignedInt(Short.reverseBytes(f.readShort()));
            int header=BclTile.le(f),baseBits=f.readUnsignedByte(),qualityBits=f.readUnsignedByte(),bins=BclTile.le(f);
            if(version!=1 || baseBits!=2 || qualityBits!=2 || bins!=4)
                throw new IOException("Expected version 1 CBCL with four two-bit quality bins: "+path);
            int[] quality={-1,-1,-1,-1};
            for(int i=0;i<bins;i++){
                int bin=BclTile.le(f),q=BclTile.le(f);
                if(bin<0 || bin>=bins || q<0 || q>63 || quality[bin]!=-1) throw new IOException("Invalid CBCL quality mapping");
                if ((bin == 0) != (q == 0)) throw new IOException("Expected zero quality only in CBCL bin zero");
                quality[bin]=q;
            }
            int count=BclTile.le(f);
            if(count<0 || header!=17L+8L*bins+16L*count || header>Files.size(path)) throw new IOException("Invalid CBCL header size");
            List<Block> pending=new ArrayList<>();List<Integer> numbers=new ArrayList<>();
            long offset=header;
            for(int i=0;i<count;i++){
                int number=BclTile.le(f),n=BclTile.le(f),uncompressed=BclTile.le(f),compressed=BclTile.le(f);
                if(number<=0 || n<0 || uncompressed!=(n+1L)/2 || compressed<0 || (n>0 && compressed==0))
                    throw new IOException("Invalid CBCL tile block");
                pending.add(new Block(path,offset,compressed,n,false,quality));numbers.add(number);offset+=compressed;
            }
            int pf=f.readUnsignedByte();
            if(pf>1 || offset!=Files.size(path)) throw new IOException("CBCL flags or compressed file size differ");
            for(int i=0;i<count;i++){
                Block b=pending.get(i);
                if(blocks.put(numbers.get(i),new Block(path,b.offset,b.compressed,b.clusters,pf==1,quality))!=null)
                    throw new IOException("Tile appears in multiple CBCL blocks: "+numbers.get(i));
            }
        }
    }

    static final class Decoder implements Closeable {
        final Block block;
        private final InputStream data;
        private int remaining,upper=-1;
        Decoder(Block b) throws IOException {
            block=b;remaining=b.clusters;
            FileChannel file=FileChannel.open(b.file);
            try {
                file.position(b.offset);
                InputStream bounded=new FilterInputStream(Channels.newInputStream(file)){
                    long left=b.compressed;
                    @Override public int read(byte[] buf,int off,int len) throws IOException {
                        if(len==0)return 0;if(left==0)return -1;
                        int n=super.read(buf,off,(int)Math.min(left,len));if(n<0)throw new EOFException("Truncated CBCL block");left-=n;return n;
                    }
                    @Override public int read() throws IOException {
                        if(left==0)return -1;int v=super.read();if(v<0)throw new EOFException("Truncated CBCL block");left--;return v;
                    }
                };
                data=b.compressed==0?bounded:new BufferedInputStream(new GZIPInputStream(bounded,32768),32768);
            }catch(IOException|RuntimeException ex){file.close();throw ex;}
        }
        byte next() throws IOException {
            if(remaining--<=0)throw new IOException("Too few declared CBCL clusters");
            int nibble=upper;
            if(nibble<0){int packed=data.read();if(packed<0)throw new EOFException("Truncated CBCL calls");nibble=packed&15;upper=packed>>>4;}
            else upper=-1;
            return (byte)(nibble==0?0:((block.qualities[nibble>>>2]<<2)|(nibble&3)));
        }
        void verifyEnd() throws IOException {
            if(remaining!=0 || data.read()!=-1)throw new IOException("CBCL cluster or uncompressed size mismatch");
        }
        public void close() throws IOException {data.close();}
    }
}
