/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Source behavior: HiC-Pro3.1.0 scripts/src/build_matrix.cpp,
 * Copyright 2015 Institut Curie, Eric Viara (BSD-3-Clause).
 */
package org.jlinalg.omics.contact;

import java.io.*;
import java.util.*;
import static org.jlinalg.omics.contact.HicProContactAudit.*;

/** Complete original upper raw maps. Source bin IDs are one based. This does not refit ICE.
 * The original BED tail condition is retained, including its possible one-base overrun.
 */
public final class HicProRawMaps {
    private HicProRawMaps(){ }
    public record Verified(int bins,int pixels,long pairs,int sourceBedTailOverruns){ }
    private static final class Builder {
        final long size;final List<Chromosome> chromosomes=new ArrayList<>();final Map<String,Chromosome> byName=new HashMap<>();final Map<Long,Long> pixels=new HashMap<>();final Limits limits;int bins;long pairs,cis;
        Builder(Map<String,Long> references,long size,Limits limits)throws IOException {
            this.size=size;this.limits=limits;if(size<1||size>Integer.MAX_VALUE)throw new IOException("Original default-step bin size exceeds the declared signed-coordinate profile");
            for(var e:references.entrySet()){
                String name=e.getKey();long length=e.getValue();if(name==null||name.isEmpty()||length<1||length>Integer.MAX_VALUE||byName.containsKey(name))throw new IOException("Require complete literal unique reference names and positive signed-coordinate lengths");
                long count=1+(length-1)/size;if(count>limits.maximumBins()-bins)throw new IOException("Whole-genome source bin capacity exceeded; no chromosome subset");var chr=new Chromosome(name,length,bins,(int)count);chromosomes.add(chr);byName.put(name,chr);bins=Math.addExact(bins,(int)count);
            }
            if(chromosomes.isEmpty())throw new IOException("Entire nonempty source chromosome population required");
        }
        int bin(String name,long position)throws IOException{var chr=byName.get(name);if(chr==null||position<1||position>chr.length())throw new IOException("Original contact chromosome/position is outside its literal complete reference");return Math.addExact(chr.firstBin(),(int)((position-1)/size));}
        void add(Pair pair)throws IOException {
            if(++pairs>limits.maximumPairs()||pairs>0xffffffffL)throw new IOException("Whole pair/count capacity exceeded; no prefix or wrapped source count admitted");int first=bin(pair.firstChromosome(),pair.firstPosition()),second=bin(pair.secondChromosome(),pair.secondPosition());if(pair.firstChromosome().equals(pair.secondChromosome()))cis++;
            long key=key(Math.min(first,second),Math.max(first,second));if(!pixels.containsKey(key)&&pixels.size()>=limits.maximumPixels())throw new IOException("Entire original raw pixel population exceeds capacity");pixels.merge(key,1L,Math::addExact);
        }
        Matrix finish(){return new Matrix(size,chromosomes,bins,pixels,pairs,cis,pairs-cis);}
    }
    /** Reference iteration order is the original chromosome-size file order, never an inferred assembly order. */
    public static Result inspect(Reader validPairs,Map<String,Long> references,List<Long> resolutions,Set<String> completeReadIds,Limits limits)throws IOException {
        Objects.requireNonNull(validPairs);Objects.requireNonNull(references);Objects.requireNonNull(resolutions);Objects.requireNonNull(limits);var builders=new ArrayList<Builder>();var seen=new HashSet<Long>();
        for(long size:resolutions){if(!seen.add(size))throw new IOException("Repeated original raw-map resolution");builders.add(new Builder(references,size,limits));}if(builders.isEmpty())throw new IOException("Declare every requested original resolution");
        Lines lines=new Lines(validPairs,limits);String row;long pairs=0,cis=0;
        while((row=lines.next())!=null){if(++pairs>limits.maximumPairs())throw new IOException("Whole source pair population exceeds capacity");Pair pair=project(row);if(completeReadIds!=null&&!completeReadIds.contains(pair.readId()))throw new IOException("Original raw contact read ID is absent from the complete captured FASTQs");if(pair.firstChromosome().equals(pair.secondChromosome()))cis++;for(var builder:builders)builder.add(pair);}
        var matrices=new ArrayList<Matrix>();for(var b:builders)matrices.add(b.finish());return new Result(pairs,cis,pairs-cis,matrices);
    }
    public static Verified verify(Matrix expected,Reader originalBed,Reader originalMatrix,Limits limits)throws IOException {
        if(expected.bins()>limits.maximumBins()||expected.pixels().size()>limits.maximumPixels())throw new IOException("Entire source matrix exceeds declared verification capacity");
        Lines bed=new Lines(originalBed,limits);int observed=0,overruns=0;
        for(var chr:expected.chromosomes()){
            long width=Math.min(expected.binSize(),chr.length());
            for(int i=0;i<chr.bins();i++){
                long start=Math.multiplyExact((long)i,width),end=Math.addExact(start,width-1);
                // Preserve original `if (end > chrsize) end = chrsize-1`, not a corrected BED clamp.
                if(end>chr.length())end=chr.length()-1;end=Math.addExact(end,1);if(end>chr.length())overruns++;
                String wanted=String.join("\t",chr.name(),Long.toString(start),Long.toString(end),Integer.toString(Math.addExact(chr.firstBin(),i)+1));if(!wanted.equals(bed.next()))throw new IOException("Complete original HiC-Pro BED geometry/ID/order differs at bin "+(observed+1));observed++;
            }
        }
        if(bed.next()!=null||observed!=expected.bins())throw new IOException("Original HiC-Pro BED population differs");
        Lines matrix=new Lines(originalMatrix,limits);long mass=0;int pixels=0;
        for(var e:new TreeMap<>(expected.pixels()).entrySet()){
            int first=(int)(e.getKey()>>>32),second=(int)(e.getKey().longValue()&0xffffffffL);String wanted=(first+1)+"\t"+(second+1)+"\t"+e.getValue();if(!wanted.equals(matrix.next()))throw new IOException("Complete original HiC-Pro raw pixel/count/order differs at pixel "+(pixels+1));mass=Math.addExact(mass,e.getValue());pixels++;
        }
        if(matrix.next()!=null||mass!=expected.pairs())throw new IOException("Original HiC-Pro raw matrix population or count mass differs");return new Verified(observed,pixels,mass,overruns);
    }
    private static final class Lines {
        final BufferedReader input;final Limits limits;long characters;
        Lines(Reader input,Limits limits){this.input=input instanceof BufferedReader b?b:new BufferedReader(input);this.limits=limits;}
        String next()throws IOException {
            if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Native original HiC-Pro map audit interrupted");
            var result=new StringBuilder();int ch;
            while((ch=input.read())!=-1){if(++characters>limits.maximumDecodedCharacters())throw new IOException("Whole source decoded-character capacity exceeded");if(ch=='\n')return result.toString();if(ch=='\r'){input.mark(1);int next=input.read();if(next=='\n'){if(++characters>limits.maximumDecodedCharacters())throw new IOException("Whole source character capacity exceeded");}else if(next!=-1)input.reset();return result.toString();}if(result.length()>=limits.maximumLineCharacters())throw new IOException("Complete original source line capacity exceeded");result.append((char)ch);}
            return result.isEmpty()?null:result.toString();
        }
    }
}
