/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Native SAW cellCut bgef expression values and wholeExp square-bin quantification. */
final class SawNative {
    static final String HELP = """
        saw bin-expression (--gem expression.gem[.gz] | --gef tissue.gef) --bin-size N --out NEW
        """;

    private SawNative() { }

    static Set<String> options(String op) {
        if (!"bin-expression".equals(op)) throw new IllegalArgumentException("Unknown native SAW operation "+op);
        return Set.of("gem","gef","bin-size","out");
    }

    static Set<String> inputs(String op) { options(op); return Set.of("gem","gef"); }

    interface ExpressionSink {
        void header(long offsetX,long offsetY,boolean exons) throws IOException;
        void accept(String gene,String name,long x,long y,long mid,long exon) throws IOException;
    }

    static Map<String,Object> run(String op,Map<String,String> opts,Path products) throws IOException {
        options(op);
        if (opts.containsKey("gem")==opts.containsKey("gef"))
            throw new IllegalArgumentException("Supply exactly one of --gem or --gef.");
        int bin = Integer.parseInt(FollowupSupport.required(opts,"bin-size"));
        if (bin<=0) throw new IllegalArgumentException("Bin size must be positive.");
        Path temp = Files.createTempDirectory(products,"bin-work-");
        try (var acc = new SawNativeBins(bin,temp)) {
            if (opts.containsKey("gem")) readGem(Path.of(FollowupSupport.required(opts,"gem")),acc);
            else SawNativeGef.read(Path.of(FollowupSupport.required(opts,"gef")),acc);
            return acc.publish(products);
        } finally {
            FollowupSupport.removeTree(temp);
        }
    }

    private static void readGem(Path path,ExpressionSink sink) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            long offsetX=0, offsetY=0;
            String line;
            while ((line=in.readLine())!=null) {
                if (!line.startsWith("#")) break;
                if (line.startsWith("#OffsetX=")) offsetX=Long.parseLong(line.substring(9).strip());
                if (line.startsWith("#OffsetY=")) offsetY=Long.parseLong(line.substring(9).strip());
            }
            if (line==null) throw new IOException("Missing geneID GEM header");
            List<String> header=List.of(line.split("\t",-1));
            int gene=header.indexOf("geneID"), name=header.indexOf("geneName"), x=header.indexOf("x"), y=header.indexOf("y");
            int mid=-1, exon=-1;
            for (int i=0;i<header.size();i++) {
                String col=header.get(i);
                if (col.equalsIgnoreCase("MIDCount") || col.equalsIgnoreCase("MIDCounts")) mid=i;
                if (col.equalsIgnoreCase("ExonCount") || col.equalsIgnoreCase("ExonCounts")) exon=i;
            }
            if (gene!=0 || x<0 || y<0 || mid<0 || header.size()!=4+(name<0?0:1)+(exon<0?0:1) ||
                    new HashSet<>(header).size()!=header.size())
                throw new IOException("Expected bin GEM columns geneID, optional geneName, x, y, MIDCount and optional ExonCount");
            sink.header(offsetX,offsetY,exon>=0);
            long rows=0;
            while ((line=in.readLine())!=null) {
                if (line.isEmpty()) continue;
                rows++;
                String[] f=line.split("\t",-1);
                if (f.length!=header.size()) throw new IOException("GEM field count mismatch at record "+rows);
                try {
                    sink.accept(f[gene],name<0?"":f[name],Long.parseLong(f[x]),Long.parseLong(f[y]),
                            Long.parseLong(f[mid]),exon<0?0:Long.parseLong(f[exon]));
                } catch (NumberFormatException e) {
                    throw new IOException("Expected integer counts and coordinates at GEM record "+rows,e);
                }
            }
        }
    }
}
