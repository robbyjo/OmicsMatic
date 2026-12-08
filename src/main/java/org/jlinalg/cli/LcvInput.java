/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Header-aware, plain or gzip-delimited LCV input. */
final class LcvInput {
    private LcvInput() {}
    static final class Table implements AutoCloseable {
        final CSVParser parser;
        final Iterator<CSVRecord> records;
        final Path path;
        final Map<String,Integer> columns=new HashMap<>();
        CSVRecord fields;
        long line;
        Table(Path path,String... required) throws IOException {
            this.path=path;
            BufferedReader reader=FollowupSupport.textReader(path);
            try {
                reader.mark(1);
                if (reader.read()!=0xfeff) reader.reset();
                parser=CSVFormat.TDF.builder().setIgnoreEmptyLines(false).get().parse(reader);
                records=parser.iterator();
                if (!records.hasNext()) throw new IOException("Empty table "+path);
                CSVRecord header=records.next();
                for (int i=0;i<header.size();i++) {
                    String name=header.get(i).strip().toUpperCase(Locale.ROOT);
                    if (name.isEmpty() || columns.putIfAbsent(name,i)!=null) throw new IOException("Empty or repeated header in "+path);
                }
                for (String name:required) if (!columns.containsKey(name)) throw new IOException("Missing "+name+" column in "+path);
            } catch (IOException | RuntimeException ex) {reader.close();throw ex;}
        }
        boolean next() throws IOException {
            if (!records.hasNext()) return false;
            fields=records.next();
            line=parser.getCurrentLineNumber();
            if(fields.size()!=columns.size()) throw invalid("Unexpected number of fields");
            return true;
        }
        String get(String name){return fields.get(columns.get(name)).strip();}
        boolean has(String name){return columns.containsKey(name);}
        IOException invalid(String why){return new IOException(why+" at "+path+" line "+line);}
        String snp() throws IOException {
            String s=get("SNP");
            if(s.isEmpty() || s.equals(".") || s.equals("NA")) throw invalid("Missing SNP identifier");
            return s;
        }
        double number(String name) throws IOException {
            try {double x=Double.parseDouble(get(name)); if(Double.isFinite(x))return x;}
            catch(NumberFormatException ignored){}
            throw invalid("Expected finite "+name);
        }
        int integer(String name) throws IOException {
            String s=get(name);
            if(name.equals("CHR") && s.regionMatches(true,0,"chr",0,3)) s=s.substring(3);
            try {int i=Integer.parseInt(s); if (i>0 && (!name.equals("CHR") || i<=22))return i;}
            catch(NumberFormatException ignored){}
            throw invalid("Invalid "+name+" (use positive positions and autosomes 1–22)");
        }
        public void close() throws IOException {parser.close();}
    }
    static final class Panel {
        int size;
        double[] ld=new double[4096], first=new double[4096], second=new double[4096], weights;
        Panel(boolean weighted){if(weighted) weights=new double[4096];}
        void add(double l,double x,double y,double w) {
            if(size==ld.length) {
                int n=Math.multiplyExact(size,2);
                ld=Arrays.copyOf(ld,n); first=Arrays.copyOf(first,n); second=Arrays.copyOf(second,n);
                if(weights!=null) weights=Arrays.copyOf(weights,n);
            }
            ld[size]=l;first[size]=x;second[size]=y;if(weights!=null)weights[size]=w;size++;
        }
        void trim(){
            ld=Arrays.copyOf(ld,size);first=Arrays.copyOf(first,size);second=Arrays.copyOf(second,size);
            if(weights!=null)weights=Arrays.copyOf(weights,size);
        }
    }
    static Panel read(Path path) throws IOException {
        try(var t=new Table(path,"CHR","BP","SNP","L2","Z1","Z2")) {
            var ids=new HashSet<String>();
            var p=new Panel(t.has("WEIGHT"));
            int previousChr=0, previousPos=0;
            while(t.next()) {
                String id=t.snp(); int chr=t.integer("CHR"), pos=t.integer("BP");
                if(chr<previousChr || chr==previousChr && pos<previousPos) throw t.invalid("Sort by genomic CHR then BP");
                if(!ids.add(id)) throw t.invalid("Repeated SNP "+id);
                previousChr=chr;previousPos=pos;
                double w=t.has("WEIGHT") ? t.number("WEIGHT") : 0;
                if(w<0) throw t.invalid("Negative regression weight");
                p.add(t.number("L2"),t.number("Z1"),t.number("Z2"),w);
            }
            p.trim();return p;
        }
    }
}
