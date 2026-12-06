/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import java.io.IOException;
import java.lang.reflect.Array;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;

/** Block reads of the named compound members of Stereo-seq GEF datasets. */
final class SawNativeGef {
    private static final int BLOCK = 65536;
    private SawNativeGef() { }

    static long vectorSize(Dataset ds) throws IOException {
        long[] dims = ds.getDimensionsAsLong();
        if (dims.length != 1) throw new IOException("Expected a rank-one GEF dataset at " + ds.getPath());
        return dims[0];
    }

    static Map<String,Object> compound(Dataset ds,long start,int count) throws IOException {
        if (!ds.isCompound()) throw new IOException("Expected GEF compound members at " + ds.getPath());
        Object data = ds.getData(new long[]{start}, new int[]{count});
        if (!(data instanceof Map<?,?> raw)) throw new IOException("Cannot read named GEF members from " + ds.getPath());
        var members = new HashMap<String,Object>();
        for (var entry : raw.entrySet()) {
            if (!(entry.getKey() instanceof String key)) throw new IOException("Unexpected GEF compound key");
            members.put(key,entry.getValue());
        }
        return members;
    }

    static long number(Object vector,int i) throws IOException {
        if (vector instanceof int[] a) return a[i];
        if (vector instanceof long[] a) return a[i];
        if (vector instanceof short[] a) return a[i];
        if (vector instanceof byte[] a) return a[i];
        if (vector instanceof BigInteger[] a) return a[i].longValueExact();
        throw new IOException("Expected an integer GEF member");
    }

    static String string(Object vector,int i) throws IOException {
        if (vector == null) throw new IOException("Missing GEF identifier member");
        Object value = Array.get(vector,i);
        if (value instanceof String s) return s;
        if (value instanceof byte[] bytes) {
            int end = 0;
            while (end < bytes.length && bytes[end] != 0) end++;
            return new String(bytes,0,end,StandardCharsets.UTF_8);
        }
        throw new IOException("Expected string GEF identifier at index "+i);
    }

    private static long attribute(Dataset ds,String name) throws IOException {
        var a = ds.getAttribute(name);
        if (a == null) throw new IOException("Missing GEF attribute "+ds.getPath()+":"+name);
        Object v = a.getData();
        if (v.getClass().isArray()) return number(v,0);
        if (v instanceof Number n) return n.longValue();
        throw new IOException("Expected integer GEF coordinate attribute "+name);
    }

    static void read(Path file,SawNative.ExpressionSink sink) throws IOException {
        try (var h = new HdfFile(file)) {
            if (!(h.getByPath("/geneExp/bin1") instanceof Group bin)) throw new IOException("Missing /geneExp/bin1. Supply a square-bin GEF with bin1 data.");
            if (!(bin.getChild("gene") instanceof Dataset genes) || !(bin.getChild("expression") instanceof Dataset exp))
                throw new IOException("Missing bin1 gene index or expression dataset.");
            Dataset exons = bin.getChild("exon") instanceof Dataset d ? d : null;
            long size = vectorSize(exp);
            if (exons != null && vectorSize(exons)!=size) throw new IOException("GEF exon and expression lengths differ");
            sink.header(attribute(exp,"minX"),attribute(exp,"minY"),exons!=null);
            long n = vectorSize(genes), pos = 0;
            Map<String,Object> block = Map.of();
            Object exonBlock = null;
            int local = 0, length = 0;
            for (long first = 0; first < n; first+=BLOCK) {
                int ng = (int)Math.min(BLOCK,n-first);
                var g = compound(genes,first,ng);
                Object ids = g.containsKey("geneID") ? g.get("geneID") : g.get("gene");
                Object names = g.containsKey("geneName") ? g.get("geneName") : (g.containsKey("geneID") ? g.get("gene") : null);
                for (int i = 0; i < ng; i++) {
                    String gene = string(ids,i), name = names == null ? "" : string(names,i);
                    long count = number(g.get("count"),i);
                    if (count < 0 || number(g.get("offset"),i)!=pos || count>size-pos)
                        throw new IOException("Invalid GEF expression range for "+gene+" at "+pos);
                    for (long row=0; row<count; row++) {
                        if (local==length) {
                            length=(int)Math.min(BLOCK,size-pos);
                            block=compound(exp,pos,length);
                            exonBlock=exons==null ? null : exons.getDataFlat(new long[]{pos},new int[]{length});
                            local=0;
                        }
                        sink.accept(gene,name,number(block.get("x"),local),number(block.get("y"),local),
                                number(block.get("count"),local),exonBlock==null ? 0 : number(exonBlock,local));
                        local++;
                        pos++;
                    }
                }
            }
            if (pos != size) throw new IOException("GEF gene ranges do not cover the complete expression dataset");
        }
    }
}
