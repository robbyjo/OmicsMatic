/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** One autosomal target from a text or SNP-major packed EIGENSTRAT trio. */
final class HaprohEigenstrat {
    private HaprohEigenstrat() {}
    record Site(String ref, String alt, int code) {}

    static Map<Long,Site> read(String prefix, String iid, String chromosome) throws IOException {
        var samples = new ArrayList<String>();
        try (var reader=FollowupSupport.textReader(Path.of(prefix+".ind"))) {
            for (String line; (line=reader.readLine())!=null;) {
                String[] f=line.strip().split("\\s+");
                if (f.length!=3) throw new IOException("Expected ID, sex and population in .ind");
                samples.add(f[0]);
            }
        }
        int sample=samples.indexOf(iid);
        if (sample<0 || samples.lastIndexOf(iid)!=sample) throw new IOException("Expected exactly one .ind row for "+iid);
        var sites=new HashMap<Long,Site>();
        try (var snps=FollowupSupport.textReader(Path.of(prefix+".snp"));
             var geno=new BufferedInputStream(Files.newInputStream(Path.of(prefix+".geno")))) {
            geno.mark(24);
            boolean packed=Arrays.equals(geno.readNBytes(4),"GENO".getBytes(StandardCharsets.US_ASCII));
            geno.reset();
            byte[] record=new byte[Math.max(48,(samples.size()+3)/4)];
            int expected=-1;
            if (packed) {
                readRecord(geno,record);
                String[] f=new String(record,StandardCharsets.US_ASCII).strip().split("\\s+");
                if (f.length<3 || Integer.parseInt(f[1])!=samples.size()) throw new IOException("Packed GENO sample count differs from .ind");
                expected=Integer.parseInt(f[2]);
            }
            var text=packed ? null : new BufferedReader(new InputStreamReader(geno,StandardCharsets.US_ASCII));
            int n=0;
            for (String line; (line=snps.readLine())!=null;) {
                int code;
                if (packed) {
                    readRecord(geno,record);
                    code=(record[sample>>>2] >>> (6-2*(sample&3))) & 3;
                } else {
                    String genotypes=text.readLine();
                    if (genotypes==null || genotypes.length()!=samples.size())
                        throw new IOException("Wrong text .geno row width or missing row at SNP "+(n+1));
                    code=genotypes.charAt(sample)-'0';
                    if (code==9) code=3;
                    else if (code<0 || code>2) throw new IOException("Invalid text .geno call at SNP "+(n+1));
                }
                n++;
                String[] f=line.strip().split("\\s+");
                if (f.length!=6) throw new IOException("Expected six .snp fields at row "+n);
                if (f[1].equals(chromosome)) sites.putIfAbsent(Long.parseLong(f[3]),new Site(f[4],f[5],code));
            }
            if (packed ? n!=expected || geno.read()!=-1 : text.readLine()!=null)
                throw new IOException("Genotype and .snp row counts differ");
        }
        return sites;
    }
    private static void readRecord(InputStream in, byte[] rec) throws IOException {
        if (in.readNBytes(rec,0,rec.length)!=rec.length) throw new EOFException("Truncated packed EIGENSTRAT .geno");
    }
}
