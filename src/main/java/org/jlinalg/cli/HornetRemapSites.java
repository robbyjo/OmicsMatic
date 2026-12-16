/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.HornetAlleles;

/** Compact chromosome index. Later rows replace earlier rows at the same position. */
final class HornetRemapSites {
    record Hit(HornetAlleles.Variant variant,int offset) {}
    private final Map<String,Chromosome> chromosomes=new HashMap<>();
    private final Map<String,String> allelePool=new HashMap<>();
    final Map<String,String> hashes=new TreeMap<>();
    long rows;
    private static final class Chromosome {
        int size;int[] pos=new int[64];String[] ref=new String[64],alt=new String[64];boolean ordered=true;
        void add(int p,String r,String a) {
            if(size>0 && p<pos[size-1]) ordered=false;
            if(size>0 && p==pos[size-1]) {ref[size-1]=r;alt[size-1]=a;return;}
            if(size==pos.length) {
                int cap=Math.addExact(size,size/2);pos=Arrays.copyOf(pos,cap);
                ref=Arrays.copyOf(ref,cap);alt=Arrays.copyOf(alt,cap);
            }
            pos[size]=p;ref[size]=r;alt[size]=a;size++;
        }
        void finish() {
            if(ordered) return;
            long[] keys=new long[size];
            for(int i=0;i<size;i++) keys[i]=((long)pos[i]<<32)|i;
            Arrays.sort(keys);
            int[] oldPos=pos;String[] oldRef=ref,oldAlt=alt;
            pos=new int[size];ref=new String[size];alt=new String[size];size=0;ordered=true;
            for(long key:keys) {int old=(int)key;add(oldPos[old],oldRef[old],oldAlt[old]);}
        }
        int lowerBound(int key) {
            int found=Arrays.binarySearch(pos,0,size,key);
            return found>=0?found:-found-1;
        }
    }
    HornetRemapSites(Path dir,String chrom,boolean studyPaired) throws IOException {
        if(!Files.isDirectory(dir)) throw new NoSuchFileException(dir.toString());
        Path all=dir.resolve("all.txt.gz");
        if(Files.isRegularFile(all)) read(all,null,chrom);
        else {
            try(var files=Files.list(dir)) {
                for(Path file:files.sorted().toList()) {
                    String name=file.getFileName().toString();
                    if(!name.endsWith(".txt.gz")||!Files.isRegularFile(file)) continue;
                    int end=name.indexOf(".snps.txt.gz");
                    String nameChrom=end<0?name:name.substring(0,end);
                    if(chrom==null||chrom.equals(nameChrom)) read(file,nameChrom,null);
                }
            }
            if(rows==0&&!studyPaired) throw new VariantScoreAnalysis.Unavailable("No matching SNP rows under "+dir+". Supply all.txt.gz or CHROM.snps.txt.gz with matching chromosome spelling");
        }
        chromosomes.values().forEach(Chromosome::finish);
    }
    private void read(Path file,String fixed,String limit) throws IOException {
        hashes.put(file.getFileName().toString(),FollowupSupport.hash(file));
        try(var in=FollowupSupport.textReader(file)) {
            String line;long n=0;
            while((line=in.readLine())!=null) {
                n++;var fields=line.trim().split("\\s+");
                int i=fixed==null?1:0;
                if(fields.length!=3+i) throw new IOException("Expected "+(3+i)+" SNP fields at "+file.getFileName()+" line "+n);
                String chrom=fixed==null?fields[0]:fixed;
                if(limit!=null&&!limit.equals(chrom)) continue;
                int p=Integer.parseInt(fields[i]);
                if(p<1) throw new IOException("SNP position must be one based at "+file.getFileName()+" line "+n);
                String ref=allelePool.computeIfAbsent(fields[i+1],k->k),alt=allelePool.computeIfAbsent(fields[i+2],k->k);
                chromosomes.computeIfAbsent(chrom,k->new Chromosome()).add(p-1,ref,alt);rows++;
            }
        }
    }
    List<Hit> hits(String chrom,SAMRecord read) {
        var result=new ArrayList<Hit>();Chromosome refs=chromosomes.get(chrom);
        if(refs==null)return result;
        for(var block:read.getAlignmentBlocks()) {
            int start=block.getReferenceStart()-1;
            long stop=(long)start+block.getLength();
            for(int i=refs.lowerBound(start);i<refs.size && refs.pos[i]<stop;i++) {
                var site=new HornetAlleles.Variant(chrom,refs.pos[i],refs.ref[i],refs.alt[i]);
                result.add(new Hit(site,block.getReadStart()-1+refs.pos[i]-start));
            }
        }
        return result;
    }
}
