/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Common tabular contracts for DEXSeq counts, published estimates and sample annotations. */
final class DexSeqTables {
    private DexSeqTables() { }
    record Id(String gene, String feature) { }
    record Row(Id id, double[] values) { }
    record Matrix(List<String> samples, List<Row> rows) { }
    static final class Header {
        final List<String> names;
        Header(String first) {
            if (first==null) throw new IllegalArgumentException("Missing TSV header");
            names=List.of(split(first.replaceFirst("^\uFEFF","")));
            if(new HashSet<>(names).size()!=names.size()) throw new IllegalArgumentException("Duplicate TSV column");
        }
        int find(String... aliases) {
            for(String a:aliases) {int i=names.indexOf(a); if(i>=0) return i;}
            throw new IllegalArgumentException("Missing column "+aliases[0]);
        }
        int optional(String name) {return names.indexOf(name);}
        String[] row(String line) {
            String[] f=split(line);
            if(f.length!=names.size()) throw new IllegalArgumentException("Expected "+names.size()+" TSV fields; found "+f.length);
            return f;
        }
    }
    static String[] split(String s) {return s.split("\t",-1);}
    static String id(String value) {
        if(value.isBlank()) throw new IllegalArgumentException("Empty sample, group or feature identifier");
        return value;
    }
    static double value(String s,boolean missing) {
        if(missing && (s.equals("NA") || s.equals("NaN") || s.isEmpty())) return Double.NaN;
        double x=FollowupSupport.finite(s,"table value");
        return x==0 ? 0 : x;
    }
    static String number(double x) {return Double.isNaN(x)?"NA":Double.toString(x);}
    static Path input(Map<String,String> o,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(o,key));
        if(!Files.exists(p)) throw new NoSuchFileException(p.toString());
        if(!Files.isRegularFile(p)) throw new IOException("Expected a file for --"+key);
        return p;
    }
    static Matrix matrix(Path file,boolean missing) throws IOException {
        try(var r=FollowupSupport.textReader(file)) {
            Header h=new Header(r.readLine());
            if(h.names.size()<3 || h.find("gene_id","groupID")!=0 || h.find("feature_id","featureID","isoform_id")!=1)
                throw new IllegalArgumentException("Expected gene_id, feature_id and one or more sample columns in "+file);
            List<String> samples=h.names.subList(2,h.names.size());
            samples.forEach(DexSeqTables::id);
            List<Row> rows=new ArrayList<>(); Set<Id> ids=new HashSet<>();
            for(String line;(line=r.readLine())!=null;) {
                String[] f=h.row(line);
                Id key=new Id(id(f[0]),id(f[1]));
                if(!ids.add(key)) throw new IllegalArgumentException("Duplicate gene/feature pair "+key);
                double[] x=new double[samples.size()];
                for(int i=0;i<x.length;i++) x[i]=value(f[i+2],missing);
                rows.add(new Row(key,x));
            }
            if(rows.isEmpty()) throw new IllegalArgumentException("No feature rows in "+file);
            return new Matrix(samples,rows);
        }
    }
    static void header(Writer out,List<String> samples) throws IOException {
        out.write("gene_id\tfeature_id\t"+String.join("\t",samples)+"\n");
    }
    static void write(Writer w,Id id,double[] x,boolean integer) throws IOException {
        w.write(id.gene+"\t"+id.feature);
        for(double v:x) {w.write('\t');w.write(integer?Long.toString((long)v):number(v));}
        w.write('\n');
    }
    static void write(Writer w,Id id,int[] x) throws IOException {
        w.write(id.gene+"\t"+id.feature);
        for(int v:x) w.write("\t"+v);
        w.write('\n');
    }
    static String choose(Map<String,String> o,String a,String b) {
        if(o.containsKey(a)==o.containsKey(b)) throw new IllegalArgumentException("Supply exactly one of --"+a+" and --"+b);
        return o.containsKey(a)?a:b;
    }
    static double probability(String s) {
        double p=value(s,true);
        if(p<0 || p>1) throw new IllegalArgumentException("Expected probability in [0,1], found "+s);
        return p;
    }
}
