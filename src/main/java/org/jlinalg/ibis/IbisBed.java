/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.ibis;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Streams the PLINK SNP-major bit rows in BIM order, with IBIS/genetio map rules. */
public final class IbisBed {
    private IbisBed() {}
    public record Counts(int chromosomes,long markers) {}
    private static final class Part {
        final String name;
        int rows,kept,lastBp;
        float lastCm;
        Part(String name){this.name=name;}
    }

    public static List<String> samples(Path fam, boolean withFamily) throws IOException {
        var ids=new ArrayList<String>();var seen=new HashSet<String>();
        try(var r=Files.newBufferedReader(fam)) {
            String line;
            while((line=r.readLine())!=null) {
                String[] fields=row(line,"FAM");
                String id=withFamily?fields[0]+":"+fields[1]:fields[1];
                if(!seen.add(id))throw new IOException("Repeated sample identifier "+id+". Use distinct FID/IID or --family-ids true.");
                ids.add(id);
            }
        }
        if(ids.isEmpty())throw new IOException("FAM contains no samples.");
        return ids;
    }
    private static String[] row(String line,String label)throws IOException {
        String[] fields=line.trim().split("\\s+");
        if(fields.length!=6)throw new IOException(label+" needs six whitespace-separated fields per row.");
        return fields;
    }
    private static float genetic(String raw)throws IOException {
        float n=Float.parseFloat(raw);
        if(!Float.isFinite(n)||n<0)throw new IOException("Invalid genetic map value "+raw);
        return n;
    }
    public static Counts scan(Path prefix,int samples,String only,boolean noConvert,float maxGap,
                              IbisDetector.Options opts,IbisDetector.Sink sink,List<String> warnings) throws IOException {
        Path bim=Path.of(prefix+".bim"),bed=Path.of(prefix+".bed");
        var parts=new ArrayList<Part>();var names=new HashSet<String>();
        Part part=null;long variants=0,accepted=0,zeroBp=0;float firstCm=-1;
        boolean fallback=false, duplicates=false;
        try(var r=Files.newBufferedReader(bim)) {
            String line;
            while((line=r.readLine())!=null) {
                String[] f=row(line,"BIM");variants++;
                if(part==null||!part.name.equals(f[0])) {
                    if(!names.add(f[0]))throw new IOException("A chromosome occurs in multiple BIM blocks: "+f[0]);
                    part=new Part(f[0]);parts.add(part);
                }
                part.rows=Math.incrementExact(part.rows);
                if(only!=null&&!only.equals(part.name))continue;
                int bp=Integer.parseInt(f[3]);
                if(bp<=0){zeroBp++;continue;}
                float cm=genetic(f[2]);
                if(accepted==0) firstCm=cm;
                if(accepted==1&&firstCm==0&&cm==0)fallback=true;
                if(fallback && cm!=0)throw new IOException("The first two genetic coordinates are zero but later coordinates are nonzero. Supply a consistent genetic map.");
                if(part.kept>0 && bp==part.lastBp)duplicates=true;
                part.kept++;part.lastBp=bp;part.lastCm=cm;accepted++;
            }
        }
        if(accepted==0)throw new EOFException("No usable BIM positions for the requested chromosome.");
        boolean multiply=false;
        for(Part p:parts)if(p.kept>0 && (fallback?(float)p.lastBp/100000000:p.lastCm)<6f)multiply=true;
        multiply&=!noConvert;
        if(zeroBp>0)warnings.add("Omitted "+zeroBp+" markers without a positive physical position.");
        if(duplicates)warnings.add("BIM contains adjacent markers with identical physical positions. IBIS retains both.");
        if(fallback)warnings.add("The first two BIM genetic positions are zero. IBIS uses the 1 cM/Mb physical approximation.");
        if(multiply)warnings.add("A chromosome ends below six map units. IBIS multiplied all map values by 100; use --no-convert true for an input already in cM.");
        int bytes=(int)((samples+3L)/4);
        long expected=Math.addExact(3,Math.multiplyExact(variants,(long)bytes));
        if(Files.size(bed)!=expected)throw new IOException("BED size does not match FAM and BIM dimensions.");
        int chromosomes=0;
        try(var data=new DataInputStream(new BufferedInputStream(Files.newInputStream(bed)));
            var r=Files.newBufferedReader(bim)) {
            if(data.readUnsignedByte()!=0x6c||data.readUnsignedByte()!=0x1b||data.readUnsignedByte()!=1)
                throw new IOException("Expected SNP-major PLINK BED magic bytes 6c 1b 01.");
            byte[] packed=new byte[bytes];
            for(Part p:parts) {
                if(p.kept==0) {
                    data.skipNBytes((long)bytes*p.rows);
                    for(int i=0;i<p.rows;i++)if(r.readLine()==null)throw new IOException("BIM changed during analysis.");
                    continue;
                }
                var chromosome=new IbisDetector.Chromosome(p.name,samples,p.kept);int k=0;
                for(int i=0;i<p.rows;i++) {
                    String line=r.readLine();if(line==null)throw new IOException("BIM changed during analysis.");
                    String[] f=row(line,"BIM");data.readFully(packed);
                    if(!f[0].equals(p.name))throw new IOException("BIM chromosome changed during analysis.");
                    int position=Integer.parseInt(f[3]);if(position<=0)continue;
                    float cm=fallback?(float)position/100000000:genetic(f[2]);
                    if(multiply)cm*=100f;
                    chromosome.add(k++,position,cm,maxGap,packed);
                }
                if(k!=p.kept)throw new IOException("BIM dimensions changed during analysis.");
                IbisDetector.detect(chromosome,opts,sink);chromosomes++;
            }
        }
        return new Counts(chromosomes,accepted);
    }
}
