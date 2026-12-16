/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** Matched, complete diploid VCF panels on one chromosome. */
final class SelscanPanel {
    record Site(String id, int bp, double map, byte[] types, double freq1, double freq2) {}
    final String chromosome;
    final int units1, units2, locusCount;
    final List<Site> sites;

    private SelscanPanel(String chromosome, int units1, int units2, int locusCount, List<Site> sites) {
        this.chromosome=chromosome;
        this.units1=units1;
        this.units2=units2;
        this.locusCount=locusCount;
        this.sites=sites;
    }

    private static int readHeader(BufferedReader reader) throws IOException {
        String line;
        while ((line=reader.readLine())!=null) {
            if (line.startsWith("##")) continue;
            String[] f=line.split("\\t",-1);
            if (f.length<10 || !f[0].equals("#CHROM") || !f[8].equals("FORMAT"))
                throw new IOException("Expected a tab-delimited VCF with sample columns");
            var names=new HashSet<String>();
            for (int i=9;i<f.length;i++) if (f[i].isEmpty() || !names.add(f[i]))
                throw new IOException("Blank or duplicate VCF sample name");
            return f.length-9;
        }
        throw new IOException("Missing VCF #CHROM header");
    }

    private static double encode(String[] fields, int samples, boolean unphased, byte[] symbols, int offset) throws IOException {
        String format=fields[8];
        if (!(format.equals("GT") || format.startsWith("GT:")))
            throw new IOException("GT must be the first FORMAT field at "+fields[0]+":"+fields[1]);
        int alt=0;
        for (int i=0;i<samples;i++) {
            String sample=fields[i+9];
            if (sample.length()<3 || (sample.length()>3 && sample.charAt(3)!=':') ||
                    (sample.charAt(0)!='0' && sample.charAt(0)!='1') || (sample.charAt(2)!='0' && sample.charAt(2)!='1') ||
                    (sample.charAt(1)!='|' && sample.charAt(1)!='/'))
                throw new IOException("A complete diploid 0/1 genotype is required at "+fields[0]+":"+fields[1]);
            if (!unphased && sample.charAt(1)!='|') throw new IOException("Unphased GT at "+fields[0]+":"+fields[1]+". Use --unphased true for a multilocus genotype scan");
            byte first=(byte)(sample.charAt(0)-'0'), second=(byte)(sample.charAt(2)-'0');
            alt+=first+second;
            if (unphased) symbols[offset++]=(byte)(first+second);
            else { symbols[offset++]=first; symbols[offset++]=second; }
        }
        return alt/(2.0*samples);
    }
    static SelscanPanel read(Path first, Path second, Path map, boolean unphased) throws IOException {
        return walk(first,second,map,unphased,true);
    }

    static int validate(Path first, Path second, Path map, boolean unphased) throws IOException {
        return walk(first,second,map,unphased,false).locusCount;
    }

    private static SelscanPanel walk(Path first, Path second, Path map, boolean unphased, boolean retain) throws IOException {
        try (var a=FollowupSupport.textReader(first);var b=FollowupSupport.textReader(second);
             var genetic=map==null?null:FollowupSupport.textReader(map)) {
            int n1=readHeader(a), n2=readHeader(b);
            int units1=unphased?n1:2*n1, units2=unphased?n2:2*n2;
            if (units1<2 || units2<2) throw new IOException("Each population needs at least two EHH units (haplotypes or diploid genotypes)");
            String chromosome=null;
            var sites=new ArrayList<Site>();
            int count=0, previousBp=0;
            double previousMap=Double.NEGATIVE_INFINITY;
            byte[] reusable=new byte[units1+units2];
            while (true) {
                String line=a.readLine(), other=b.readLine();
                if (line==null && other==null) break;
                if (line==null || other==null) throw new IOException("VCFs have unequal locus counts");
                String[] f=line.split("\\t",-1), g=other.split("\\t",-1);
                if (f.length!=9+n1 || g.length!=9+n2) throw new IOException("Inconsistent VCF sample field count at locus "+(count+1));
                if (!f[0].equals(g[0]) || !f[1].equals(g[1]) || !f[3].equals(g[3]) || !f[4].equals(g[4]))
                    throw new IOException("Chromosome/position/REF/ALT mismatch between VCFs at locus "+(count+1));
                if (chromosome==null) chromosome=f[0];
                if (!chromosome.equals(f[0]) || f[0].isEmpty()) throw new IOException("Supply a single chromosome per scan");
                int bp=Integer.parseInt(f[1]);
                if (bp<1 || f[3].isEmpty() || f[3].equals(".") || f[4].isEmpty() || f[4].equals(".") || f[4].contains(",") || f[4].equals(f[3]))
                    throw new IOException("Expected a biallelic variant with a positive position at "+f[0]+":"+f[1]);
                String id=f[2];
                double position=bp;
                if (genetic!=null) {
                    String row=genetic.readLine();
                    if (row==null) throw new IOException("Map has fewer records than VCFs");
                    String[] m=row.strip().split("\\s+");
                    if (m.length!=4 || !m[0].equals(chromosome) || Integer.parseInt(m[3])!=bp)
                        throw new IOException("Expected CHR ID genetic_position BP in matched VCF order at "+chromosome+":"+bp);
                    id=m[1]; position=Double.parseDouble(m[2]);
                }
                if (!Double.isFinite(position)) throw new IOException("Non-finite genetic map position at "+bp);
                if (bp<previousBp || position<previousMap) throw new IOException("Physical and genetic map positions must not decrease at "+bp);
                previousBp=bp; previousMap=position; count++;
                byte[] types=retain?new byte[units1+units2]:reusable;
                double freq1=encode(f,n1,unphased,types,0), freq2=encode(g,n2,unphased,types,units1);
                if (retain) sites.add(new Site(id,bp,position,types,freq1,freq2));
            }
            if (genetic!=null && genetic.readLine()!=null) throw new IOException("Map has extra records after the last VCF locus");
            if (count==0) throw new IOException("No variant records in the paired VCFs");
            return new SelscanPanel(chromosome,units1,units2,count,List.copyOf(sites));
        }
    }
}
