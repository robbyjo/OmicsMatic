/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.compress.compressors.lz4.FramedLZ4CompressorInputStream;
import org.apache.commons.compress.compressors.lz4.FramedLZ4CompressorOutputStream;

/** Locityper 0.18.0 stores two blocks in allele order, off-target counts first. */
final class JellyfishPanel {
    private JellyfishPanel() {}

    private static void varint(OutputStream out, long value) throws IOException {
        if (value<0 || value>0xffff_ffffL) throw new IOException("Value outside Locityper panel limits.");
        while (value>=128) {
            out.write((int)(value&127)|128);
            value>>>=7;
        }
        out.write((int)value);
    }

    static void write(Path haplotypes, Path table, Path output, int k, int counterBytes) throws IOException {
        Map<String,Long> lengths = new LinkedHashMap<>();
        JellyfishWords.read(haplotypes,new JellyfishWords.Visitor() {
            private String id;
            private long length;
            @Override public void start(String name) { id=name; length=0; }
            @Override public void base(char base) { length++; }
            @Override public void end() { lengths.put(id,Math.max(0,length-k+1)); }
        });
        try (var out = new BufferedOutputStream(new FramedLZ4CompressorOutputStream(
                Files.newOutputStream(output,StandardOpenOption.CREATE_NEW)))) {
            // Include empty arrays for records shorter than k.
            for (int column : new int[]{7,5}) {
                out.write(k);
                out.write(Math.min(2,counterBytes));
                varint(out,lengths.size());
                try (var in = Files.newBufferedReader(table)) {
                    String header = in.readLine();
                    if (header==null || !header.endsWith("\toff_target_count\tmasked"))
                        throw new IOException("Unexpected locus table columns.");
                    String row=in.readLine();
                    while (row!=null && row.startsWith("reference\t")) row=in.readLine();
                    for (var allele : lengths.entrySet()) {
                        varint(out,allele.getValue());
                        for (long i=0;i<allele.getValue();i++) {
                            if (row==null) throw new IOException("Incomplete haplotype count table.");
                            String[] f=row.split("\t",-1);
                            if (f.length!=9 || !f[0].equals("haplotype") || !f[1].equals(allele.getKey())
                                    || Long.parseLong(f[2])!=i) throw new IOException("Haplotype order mismatch.");
                            varint(out,Long.parseLong(f[column]));
                            row=in.readLine();
                        }
                    }
                    if (row!=null) throw new IOException("Unexpected trailing haplotype counts.");
                }
            }
        }
    }

    static void compare(Path expected, Path actual) throws IOException {
        try (var a = new FramedLZ4CompressorInputStream(new BufferedInputStream(Files.newInputStream(expected)),true);
             var b = new FramedLZ4CompressorInputStream(new BufferedInputStream(Files.newInputStream(actual)),true)) {
            byte[] x=new byte[65536], y=new byte[65536];
            while (true) {
                int n=a.readNBytes(x,0,x.length), m=b.readNBytes(y,0,y.length);
                if (n!=m || !Arrays.equals(x,0,n,y,0,m))
                    throw new IOException("Locityper counts differ. Check haplotype order, assembly, target, k and count settings.");
                if (n==0) return;
            }
        }
    }
}
