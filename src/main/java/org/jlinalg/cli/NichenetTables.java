/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

final class NichenetTables {
    private NichenetTables() {}
    static final class Rows implements AutoCloseable {
        final CSVParser parser;
        final Iterator<CSVRecord> rows;
        final Path path;
        Rows(Path file) throws IOException {
            path=file;
            var in=FollowupSupport.textReader(file);
            try {
                in.mark(1);
                if(in.read()!=0xfeff) in.reset();
                parser=CSVFormat.TDF.parse(in);
                rows=parser.iterator();
            } catch(IOException|RuntimeException ex) {in.close();throw ex;}
        }
        List<String> header() throws IOException {
            if(!rows.hasNext())throw new IOException("Empty input "+path);
            return rows.next().toList();
        }
        void width(CSVRecord row,int n) throws IOException {
            if(row.size()!=n)throw new IOException("Wrong number of fields in "+path+" at record "+row.getRecordNumber());
        }
        @Override public void close() throws IOException {parser.close();}
    }
    static List<String> list(Path file) throws IOException {
        var names=new ArrayList<String>();
        try(var input=new Rows(file)) {
            while(input.rows.hasNext()) {
                var row=input.rows.next();input.width(row,1);
                names.add(name(row.get(0),file));
            }
        }
        return names;
    }
    static String name(String text,Path path) throws IOException {
        if(text.isBlank() || !text.equals(text.strip()) || text.contains("\n") || text.contains("\r") || text.contains("\t"))
            throw new IOException("Blank, padded or multiline identifier in "+path);
        return text;
    }
    static double number(String text, Path file) throws IOException {
        try {double v=Double.parseDouble(text);if(Double.isFinite(v))return v;}
        catch(NumberFormatException ignored){}
        throw new IOException("Expected finite numeric value in "+file+", found '"+text+"'");
    }
    static Map<String,Integer> index(List<String> names,Path file) throws IOException {
        var indexes=new LinkedHashMap<String,Integer>();
        for(int i=0;i<names.size();i++) {
            String key=name(names.get(i),file);
            if(indexes.putIfAbsent(key,i)!=null)throw new IOException("Duplicate identifier "+key+" in "+file);
        }
        return indexes;
    }
    static Path input(Map<String,String> o,String key,Map<String,Object> manifest) throws IOException {
        return SpageCli.input(o,key,manifest);
    }
    static void listOutput(Path out,List<String> values) throws IOException {
        try(var writer=Files.newBufferedWriter(out)) {
            for(String s:values) {CSVFormat.TDF.print(s,writer,true);writer.write('\n');}
        }
    }
    record Model(List<String> targets, Map<String,Integer> positions, Map<String,double[]> columns) {}
    static Model model(Path file,List<String> ligands) throws IOException {
        try(var in=new Rows(file)) {
            var header=in.header();
            if(header.size()<2 || !Set.of("target","gene","").contains(header.get(0).toLowerCase(Locale.ROOT)))
                throw new IOException("The first model header must be target, gene or empty, followed by ligand names");
            var all=index(header.subList(1,header.size()),file);
            var selected=new ArrayList<>(new LinkedHashSet<>(ligands));
            if(selected.isEmpty())throw new IOException("No candidate ligands supplied");
            int[] source=new int[selected.size()];
            double[][] columns=new double[selected.size()][1024];
            for(int j=0;j<selected.size();j++) {
                Integer idx=all.get(selected.get(j));
                if(idx==null)throw new IOException("Candidate ligand absent from model: "+selected.get(j)+". Check species and gene symbols");
                source[j]=idx+1;
            }
            var genes=new ArrayList<String>();var positions=new HashMap<String,Integer>();
            while(in.rows.hasNext()) {
                var row=in.rows.next();in.width(row,header.size());
                String gene=name(row.get(0),file);int i=genes.size();
                if(positions.putIfAbsent(gene,i)!=null)throw new IOException("Duplicate target in model: "+gene);
                genes.add(gene);
                for(int j=0;j<selected.size();j++) {
                    if(i==columns[j].length) columns[j]=Arrays.copyOf(columns[j],Math.multiplyExact(i,2));
                    columns[j][i]=number(row.get(source[j]),file);
                }
            }
            if(genes.isEmpty())throw new IOException("Empty target axis in model");
            var map=new LinkedHashMap<String,double[]>();
            for(int j=0;j<selected.size();j++)map.put(selected.get(j),Arrays.copyOf(columns[j],genes.size()));
            return new Model(genes,positions,map);
        }
    }
    record Edge(String from,String to) {}
    interface EdgeConsumer { void accept(Edge edge, double w) throws IOException; }
    static void network(Path file,boolean weighted,EdgeConsumer sink) throws IOException {
        try(var in=new Rows(file)) {
            var header=in.header();var cols=index(header,file);
            for(String col:weighted?List.of("from","to","weight"):List.of("from","to"))
                if(!cols.containsKey(col))throw new IOException("Network "+file+" lacks "+col);
            while(in.rows.hasNext()) {
                var row=in.rows.next();in.width(row,header.size());
                var edge=new Edge(name(row.get(cols.get("from")),file),name(row.get(cols.get("to")),file));
                sink.accept(edge,weighted?number(row.get(cols.get("weight")),file):1);
            }
        }
    }
}
