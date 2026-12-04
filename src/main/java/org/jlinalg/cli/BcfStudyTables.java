/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class BcfStudyTables {
    private BcfStudyTables() {}
    private static final class Counts { long sites, regions, bases; }

    static List<String> roh(Path raw, Path dir, List<String> samples, long minBp, double minQuality,
                            Long denominator) throws IOException {
        Map<String,Counts> bySample=new LinkedHashMap<>();
        for (String sample:samples) bySample.put(sample,new Counts());
        try (var input=Files.newBufferedReader(raw);var selected=Files.newBufferedWriter(dir.resolve("regions.tsv"))) {
            selected.write("sample\tchrom\tstart\tend\tbp\tmarkers\tquality\n");
            for (String line; (line=input.readLine())!=null;) {
                if (line.startsWith("#") || line.isEmpty()) continue;
                String[] v=line.split("\t",-1);
                if (v.length<2 || !bySample.containsKey(v[1])) throw new IOException("Unknown sample in ROH output");
                Counts counts=bySample.get(v[1]);
                if (v[0].equals("ST") && v.length==6) {counts.sites++;continue;}
                if (!v[0].equals("RG") || v.length!=8) throw new IOException("Unexpected BCFtools roh record");
                long start=Long.parseLong(v[3]),end=Long.parseLong(v[4]),length=Long.parseLong(v[5]);
                double quality=Double.parseDouble(v[7]);
                if (start<1 || end<start || length!=end-start+1 || Long.parseLong(v[6])<1 || !Double.isFinite(quality))
                    throw new IOException("Invalid BCFtools ROH interval");
                if (length>minBp && quality>=minQuality) {
                    selected.write(line.substring(3)); selected.newLine();
                    counts.regions++;counts.bases=Math.addExact(counts.bases,length);
                }
            }
        }
        List<String> warnings=new ArrayList<>();
        try (var w=Files.newBufferedWriter(dir.resolve("roh-summary.tsv"))) {
            w.write("sample\tstate_sites\tregions\ttotal_bp\tfraction_of_supplied_genome\n");
            for (var e:bySample.entrySet()) {
                var c=e.getValue();
                if (c.sites==0 && c.regions>0) throw new IOException("Regions reported without state observations");
                if (c.sites==0) warnings.add("No informative ROH sites for "+e.getKey()+". Check allele frequencies, PL or GT settings and the input population.");
                w.write(e.getKey()+"\t"+c.sites+"\t"+(c.sites==0?"NA":Long.toString(c.regions))+"\t"+
                    (c.sites==0?"NA":Long.toString(c.bases))+"\t"+
                    (denominator==null || c.sites==0?"NA":Double.toString((double)c.bases/denominator))+"\n");
            }
        }
        return warnings;
    }

    static void reverseRegion(Path forward, Path result) throws IOException {
        String alphabet="ACGTRYSWKMBDHVNacgtryswkmbdhvn",complement="TGCAYRSWMKVHDBNtgcayrswmkvhdbn";
        try (var in=new RandomAccessFile(forward.toFile(),"r");var out=Files.newBufferedWriter(result)) {
            String header=in.readLine();
            if(header==null || !header.startsWith(">")) throw new IOException("Expected a regional consensus FASTA");
            out.write(header+" strand=-");out.newLine();
            long begin=in.getFilePointer(),end=in.length();byte[] block=new byte[65536];int column=0;
            while (end>begin) {
                int size=(int)Math.min(block.length,end-begin);
                end-=size;in.seek(end);in.readFully(block,0,size);
                for(int i=size-1;i>=0;i--) {
                    int ch=block[i]&255;
                    if(ch=='\r' || ch=='\n')continue;
                    int index=alphabet.indexOf(ch);
                    if(index<0)throw new IOException("Unexpected nucleotide or additional FASTA header in regional consensus");
                    out.write(complement.charAt(index));
                    if (++column==60) {out.newLine();column=0;}
                }
            }
            if(column!=0)out.newLine();
        }
    }

    static long transcripts(Path table, Path map, Path output) throws IOException {
        Map<String,String> mane=new HashMap<>(),canonical=new HashMap<>();
        try (var r=Files.newBufferedReader(map)) {
            if (!"gene\ttranscript\tpriority".equals(r.readLine())) throw new IOException("Expected gene, transcript and priority TSV columns");
            for (String line; (line=r.readLine())!=null;) {
                String[] v=line.split("\t",-1);
                if (v.length!=3 || v[0].isBlank() || v[1].isBlank()) throw new IOException("Invalid transcript map row");
                Map<String,String> group=switch(v[2]) {
                    case "MANE_SELECT" -> mane;
                    case "GENCODE_CANONICAL" -> canonical;
                    default -> throw new IOException("Unknown transcript priority "+v[2]);
                };
                String previous=group.putIfAbsent(v[0],v[1]);
                if (previous!=null && !previous.equals(v[1])) throw new IOException("Conflicting "+v[2]+" transcripts for "+v[0]);
            }
        }
        if (mane.isEmpty() && canonical.isEmpty()) throw new IOException("Transcript map is empty");
        long n=0;
        try (var r=Files.newBufferedReader(table);var w=Files.newBufferedWriter(output)) {
            w.write("chrom\tpos\tref\talts\tvep_allele\tgene\ttranscript\tbiotype\tconsequence\tpriority\n");
            for (String line; (line=r.readLine())!=null;) {
                String[] v=line.split("\t",-1);
                if (v.length!=9) throw new IOException("Unexpected split-vep record");
                String gene=v[5],target=mane.getOrDefault(gene,canonical.get(gene));
                if (v[6].equals(target) && v[7].equals("protein_coding")) {
                    n++;w.write(line+"\t"+(mane.containsKey(gene)?"MANE_SELECT":"GENCODE_CANONICAL"));w.newLine();
                }
            }
        }
        return n;
    }
}
