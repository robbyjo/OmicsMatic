/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;

/** Validate a preconstructed phased panel. Never drop or normalize variant alleles. */
final class PanGeniePanel {
    private PanGeniePanel() {}
    private record Sequence(long offset, long length) {}
    record Panel(String digest, long records) {}

    private static MessageDigest digest() {
        try { return MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException e) { throw new AssertionError(e); }
    }

    static String name(String s) throws IOException {
        if (s == null || !s.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,179}"))
            throw new IOException("Use simple, unique contig and sample names without spaces or path separators");
        return s;
    }

    private static Map<String,Sequence> index(Path reference, RandomAccessFile flat) throws IOException {
        var map = new HashMap<String,Sequence>();
        String last = null;
        long off = 0;
        try (var in = Files.newBufferedReader(reference)) {
            for (String s; (s = in.readLine()) != null;) {
                if (s.startsWith(">")) {
                    if (last != null) map.put(last,new Sequence(off,flat.getFilePointer()-off));
                    last = name(s.substring(1).split("\\s+",2)[0]);
                    off = flat.getFilePointer();
                    if (map.containsKey(last)) throw new IOException("Repeated FASTA contig");
                } else {
                    if (last == null || s.isEmpty() || !s.matches("[ACGTNacgtn]+"))
                        throw new IOException("Supply uncompressed reference FASTA with ACGTN bases");
                    flat.writeBytes(s.toUpperCase(Locale.ROOT));
                }
            }
        }
        if (last != null) map.put(last,new Sequence(off,flat.getFilePointer()-off));
        if (last == null || map.values().stream().anyMatch(s->s.length==0))
            throw new IOException("Missing FASTA sequence");
        return map;
    }

    static Panel prepare(Path ref, Path panel, Path normalized, Path scratch) throws IOException {
        try (var flat = new RandomAccessFile(scratch.toFile(),"rw");
             var output = Files.newBufferedWriter(normalized,StandardOpenOption.CREATE_NEW)) {
            return inspect(panel,index(ref,flat),flat,output,null);
        } finally { Files.deleteIfExists(scratch); }
    }

    /** Check positions and literal allele order even when the release changes chromosome order. */
    static Panel result(Path vcf, List<String> samples) throws IOException {
        return inspect(vcf,null,null,null,samples);
    }

    private static Panel inspect(Path vcf, Map<String,Sequence> reference, RandomAccessFile flat,
                                 BufferedWriter out, List<String> expected) throws IOException {
        var perChrom = new TreeMap<String,MessageDigest>();
        boolean input = out != null;
        String chrom = "";
        String[] phases = null;
        long after = 0, records = 0;
        int width = 0;
        try (var in = FollowupSupport.textReader(vcf)) {
            for (String s; (s=in.readLine())!=null;) {
                if (width==0 && s.startsWith("##")) {
                    if (input) out.write(s+"\n");
                    continue;
                }
                String[] f=s.split("\t",-1);
                if (width==0) {
                    if (f.length<10 || !s.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                        throw new IOException("Expected a VCF header with samples");
                    width=f.length;
                    var names=Arrays.asList(f).subList(9,width);
                    if (input && names.size()>127) throw new IOException("These releases support at most 127 diploid panel samples");
                    if (new HashSet<>(names).size()!=names.size() || !input && !names.equals(expected))
                        throw new IOException("Duplicate or unexpected VCF samples");
                    for (String sample:names) name(sample);
                    if (input) out.write(s+"\n");
                    continue;
                }
                if (f.length!=width) throw new IOException("Inconsistent VCF column count");
                if (!f[0].equals(chrom)) {
                    chrom=name(f[0]);
                    after=0;
                    if (perChrom.put(chrom,digest())!=null) throw new IOException("Group VCF records by contig");
                    phases=new String[width];
                }
                long start=Long.parseLong(f[1])-1;
                if (start < after || start > Integer.MAX_VALUE || f[3].isEmpty())
                    throw new IOException("Check VCF order, contig size and non-overlapping bubble representation");
                after=start+f[3].length();
                if (input) {
                    var seq=reference.get(chrom);
                    if (seq==null || start<62 || after+62>seq.length)
                        throw new IOException("Check reference contigs and leave 62 bases on both sides for k=31");
                    if (!f[3].matches("[ACGT]+")) throw new IOException("Use literal uppercase REF");
                    flat.seek(seq.offset+start);
                    byte[] bases=new byte[f[3].length()];
                    flat.readFully(bases);
                    if (!Arrays.equals(bases,f[3].getBytes(StandardCharsets.US_ASCII)))
                        throw new IOException("REF mismatch at "+chrom+" "+f[1]);
                    checkAlleles(f,phases);
                    out.write(String.join("\t",f)+"\n");
                }
                perChrom.get(chrom).update((f[1]+"\t"+f[3]+"\t"+f[4]+"\n").getBytes(StandardCharsets.US_ASCII));
                records++;
            }
        }
        if (records==0) throw new IOException("No panel sites. Check the graph and selection");
        var md=digest();
        perChrom.forEach((k,v)->{
            md.update((k+"\t").getBytes(StandardCharsets.US_ASCII));
            md.update(v.digest());
        });
        return new Panel(HexFormat.of().formatHex(md.digest()),records);
    }

    private static void checkAlleles(String[] f,String[] phases) throws IOException {
        String[] alt=f[4].split(",",-1);
        var alleles=new HashSet<String>();
        alleles.add(f[3]);
        for (String a:alt)
            if (!a.matches("[ACGT]+") || !alleles.add(a))
                throw new IOException("Require distinct sequence-resolved uppercase ALT alleles");
        var format=Arrays.asList(f[8].split(":",-1));
        if (!format.get(0).equals("GT") || new HashSet<>(format).size()!=format.size())
            throw new IOException("Use a unique GT-first FORMAT");
        int ps=format.indexOf("PS"), missing=0;
        for (int i=9;i<f.length;i++) {
            String[] data=f[i].split(":",-1);
            String[] gt=data[0].split("\\|",-1);
            if (gt.length!=2 || data.length>format.size())
                throw new IOException("Require phased diploid panel genotypes in a single block per chromosome");
            if (ps>=0 && ps<data.length && !data[ps].equals(".")) {
                if (phases[i]!=null && !phases[i].equals(data[ps])) throw new IOException("Multiple phase sets on one chromosome");
                phases[i]=data[ps];
            }
            for (String a:gt) {
                if (a.equals(".")) missing++;
                else if (!a.matches("0|[1-9][0-9]*") || Integer.parseInt(a)>alt.length)
                    throw new IOException("Invalid haplotype allele index");
            }
            f[i]=data[0];
        }
        f[8]="GT";
        if (alt.length+missing>254) throw new IOException("Too many ALT or missing haplotypes for this release");
        for (String x:f[7].split(";"))
            if (x.startsWith("ID=") && x.substring(3).split(",",-1).length!=alt.length)
                throw new IOException("INFO/ID count differs from ALT count");
    }
}
