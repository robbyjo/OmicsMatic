/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Input, observed allele counts, and reference-population filtering for the Harding 1.1.2 scan. */
final class XpClrScanData {
    record Site(int position, double genetic, int altA, int totalA, double freqB, byte[] ld) {}
    final List<Site> sites = new ArrayList<>();
    int records, multiallelic, missing, fixed, samplesA, samplesB, previous;
    long slashHeterozygotes, paddedHaploids;
    final boolean phased;
    private XpClrScanData(boolean phased) { this.phased = phased; }

    static XpClrScanData read(Map<String,String> options, String chrom, double rate, boolean phased) throws IOException {
        var data = new XpClrScanData(phased);
        if (options.containsKey("vcf")) {
            for (var name : List.of("map", "pop-a", "pop-b"))
                if (options.containsKey(name)) throw new IOException("Choose VCF input or the three text files");
            data.vcf(file(options,"vcf"), samples(options,"samples-a"), samples(options,"samples-b"), chrom, rate);
        } else {
            for (var name : List.of("samples-a", "samples-b", "rrate"))
                if (options.containsKey(name)) throw new IOException("--" + name + " requires --vcf");
            data.text(file(options,"map"), file(options,"pop-a"), file(options,"pop-b"), chrom);
        }
        if (data.sites.isEmpty())
            throw new IOException("No eligible sites on " + chrom + " for these two populations; check contig, allele calls and population order");
        // The reference implementation indexes the observed ALT1 counts column for population A.
        if (data.sites.stream().noneMatch(s -> s.altA() > 0))
            throw new IOException("Population A has no observed alternative alleles across all eligible sites");
        return data;
    }

    private static Path file(Map<String,String> options, String key) {
        return Path.of(FollowupSupport.required(options,key));
    }

    private static Set<String> samples(Map<String,String> options, String key) throws IOException {
        String arg = FollowupSupport.required(options,key);
        List<String> ids = arg.contains(",") ? Arrays.asList(arg.split(",",-1)) : Files.readAllLines(Path.of(arg));
        var group = new LinkedHashSet<String>();
        for (String id : ids) {
            id = id.strip();
            if (id.isEmpty() || !group.add(id)) throw new IOException("Blank or repeated sample ID in --" + key + ": " + id);
        }
        if (group.isEmpty()) throw new IOException("Empty --" + key);
        return group;
    }

    private static int[] columns(String[] header, Set<String> group) throws IOException {
        var found = new ArrayList<Integer>();
        var absent = new LinkedHashSet<>(group);
        for (int j=9; j<header.length; j++) if (group.contains(header[j])) {
            if (!absent.remove(header[j])) throw new IOException("Repeated VCF sample ID: " + header[j]);
            found.add(j);
        }
        if (!absent.isEmpty()) throw new IOException("Sample missing from the VCF: " + absent.iterator().next());
        return found.stream().mapToInt(i -> i).toArray();
    }

    private void vcf(Path path, Set<String> a, Set<String> b, String chrom, double rate) throws IOException {
        if (!Collections.disjoint(a,b)) throw new IOException("Provide disjoint sample populations");
        try (var in = FollowupSupport.textReader(path)) {
            String line;
            int[] colA=null, colB=null;
            int width=0;
            while ((line = in.readLine()) != null) {
                if (line.startsWith("##")) continue;
                if (line.startsWith("#CHROM\t")) {
                    if (colA != null) throw new IOException("Repeated VCF header");
                    var header = line.split("\t",-1);
                    colA=columns(header,a); colB=columns(header,b); width=header.length;
                    samplesA=colA.length; samplesB=colB.length;
                    continue;
                }
                if (colA == null) throw new IOException("Expected a VCF #CHROM header with sample IDs");
                if (!line.startsWith(chrom + "\t")) continue;
                var fields=line.split("\t",-1);
                if (fields.length != width) throw new IOException("Wrong number of VCF sample columns on " + chrom);
                int pos=position(fields[1]);
                int gti=Arrays.asList(fields[8].split(":",-1)).indexOf("GT");
                if (gti < 0) { records++; missing++; continue; }
                var callsA = new byte[2*colA.length];
                var callsB = new byte[2*colB.length];
                calls(fields,colA,gti,callsA,false,pos);
                calls(fields,colB,gti,callsB,true,pos);
                add(pos,pos*rate,callsA,callsB);
            }
            if (colA == null) throw new IOException("Missing VCF #CHROM header");
        }
    }

    private void calls(String[] fields,int[] columns,int gti,byte[] calls,boolean groupB,int pos) throws IOException {
        for (int i=0; i<columns.length; i++) {
            String field=fields[columns[i]];
            int from=0;
            for (int j=0; j<gti; j++) {
                int end=field.indexOf(':',from);
                if (end<0) { from=field.length(); break; }
                from=end+1;
            }
            int end=field.indexOf(':',from);
            if (end<0) end=field.length();
            int sep=-1;
            for (int j=from; j<end; j++) if (field.charAt(j)=='/' || field.charAt(j)=='|') {
                if (sep>=0) throw new IOException("Polyploid GT at position " + pos + "; supply diploid-coded variants without truncating chromosome copies");
                sep=j;
            }
            byte left=from==end ? -1 : allele(field,from,sep<0?end:sep,pos);
            byte right=sep<0 ? -1 : allele(field,sep+1,end,pos);
            if (sep<0 && left>=0) paddedHaploids++;
            if (phased && groupB && sep>=0 && field.charAt(sep)=='/' && left>=0 && right>=0 && left!=right)
                slashHeterozygotes++;
            calls[2*i]=left; calls[2*i+1]=right;
        }
    }

    private static byte allele(String field,int from,int end,int pos) throws IOException {
        if (end==from+1 && field.charAt(from)=='.') return -1;
        if (end==from) throw new IOException("Empty GT allele at " + pos);
        int code=0;
        for (int i=from;i<end;i++) {
            char ch=field.charAt(i);
            if (ch<'0'||ch>'9') throw new IOException("Invalid GT allele at " + pos);
            code=Math.min(2,10*code+ch-'0');
        }
        return (byte)code;
    }

    private int position(String text) throws IOException {
        int n=Integer.parseInt(text);
        if (n<=0 || n<previous) throw new IOException("Expected sorted positive positions on one chromosome: " + text);
        previous=n;
        return n;
    }

    private void text(Path map,Path popA,Path popB,String chrom) throws IOException {
        try (var index=FollowupSupport.textReader(map); var a=FollowupSupport.textReader(popA); var b=FollowupSupport.textReader(popB)) {
            String line;
            while ((line=index.readLine())!=null) {
                var fields=line.strip().split("\\s+");
                if (fields.length!=6 || !fields[1].equals(chrom))
                    throw new IOException("Expected a six-column, single-chromosome map for " + chrom + " at row " + (records+1));
                int pos=position(fields[3]);
                double genetic=FollowupSupport.finite(fields[2],"genetic distance");
                byte[] ca=textCalls(a.readLine(),samplesA,pos), cb=textCalls(b.readLine(),samplesB,pos);
                samplesA=ca.length/2; samplesB=cb.length/2;
                add(pos,genetic,ca,cb);
            }
            if (a.readLine()!=null || b.readLine()!=null) throw new IOException("Extra genotype rows after the end of the map");
        }
    }

    private static byte[] textCalls(String line,int samples,int pos) throws IOException {
        if (line==null) throw new IOException("Missing aligned genotype row at " + pos);
        String[] tokens=line.strip().split("\\s+");
        if (tokens.length%2!=0 || samples!=0 && tokens.length!=2*samples)
            throw new IOException("Expected one allele pair per sample at " + pos);
        byte[] result=new byte[tokens.length];
        for (int j=0; j<tokens.length;j++) {
            int value=Integer.parseInt(tokens[j]);
            if (value < -1 || value > 127) throw new IOException("Expected -1 or a nonnegative int8 allele at " + pos);
            result[j]=(byte)Math.min(value,2);
        }
        return result;
    }

    private void add(int pos,double genetic,byte[] a,byte[] b) {
        records++;
        int[] ca=new int[3], cb=new int[3];
        for (byte allele:a) if (allele>=0) ca[allele]++;
        for (byte allele:b) if (allele>=0) cb[allele]++;
        if (ca[2]>0 || cb[2]>0) { multiallelic++; return; }
        int na=ca[0]+ca[1], nb=cb[0]+cb[1];
        if (na==0 || nb==0) { missing++; return; }
        if (cb[0]<2 || cb[1]<2) { fixed++; return; }
        byte[] ld=b;
        if (!phased) {
            ld=new byte[b.length/2];
            for (int j=0;j<ld.length;j++) ld[j]=(byte)((b[2*j]>0?1:0)+(b[2*j+1]>0?1:0));
        }
        sites.add(new Site(pos,genetic,ca[1],na,cb[1]/(double)nb,ld));
    }
}
