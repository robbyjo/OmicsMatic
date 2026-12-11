/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class BclSampleSheet {
    record Sample(String id,String name,String project,int number) {}
    record Entry(Sample sample,String i7,String i5) {}
    static final Sample UNKNOWN=new Sample("Undetermined","Undetermined","",0);
    final Map<Integer,List<Entry>> lanes=new TreeMap<>();
    final int mismatchI7, mismatchI5;
    final boolean reverseI5;

    BclSampleSheet(Path file,BclRun run,int mismatch,String orientation) throws IOException {
        this(Files.readAllLines(file), run, mismatch, mismatch, orientation);
    }

    BclSampleSheet(List<String> lines, BclRun run, int mismatchI7, int mismatchI5, String orientation) throws IOException {
        this.mismatchI7=mismatchI7;
        this.mismatchI5=mismatchI5;
        var indexes=run.reads().stream().filter(BclRun.Read::index).map(BclRun.Read::length).toList();
        if(indexes.size()==2 && orientation==null) throw new IOException("Choose --i5-orientation sequenced or reverse-complement for dual indexing");
        if(orientation!=null && (indexes.size()!=2 || !Set.of("sequenced","reverse-complement").contains(orientation)))
            throw new IOException("--i5-orientation applies to a dual-index run and must be sequenced or reverse-complement");
        reverseI5="reverse-complement".equals(orientation);
        Map<String,Sample> samples=new LinkedHashMap<>();
        List<Integer> templateLengths=new ArrayList<>();
        String section="";
        Set<String> sections=new HashSet<>();
        List<String> header=null;
        for(String line:lines) {
            List<String> row=csv(line.replace("\ufeff",""));
            if(row.stream().allMatch(String::isBlank)) continue;
            String key=row.get(0);
            if(key.startsWith("[") && key.endsWith("]")) {
                section=key.toLowerCase(Locale.ROOT);
                if(!Set.of("[header]","[data]","[reads]","[settings]").contains(section) || !sections.add(section))
                    throw new IOException("Unsupported or repeated sample-sheet section: "+key);
                continue;
            }
            if(section.equals("[header]")) continue;
            if(section.equals("[settings]")) throw new IOException("Unsupported sample-sheet setting: "+key+". Supply a sheet for untrimmed reads.");
            if(section.equals("[reads]")) {templateLengths.add(Integer.parseInt(key));continue;}
            if(!section.equals("[data]")) throw new IOException("Expected a v1 sample sheet with a [Data] section");
            if(header==null) {
                header=row.stream().map(v->v.toLowerCase(Locale.ROOT)).toList();
                Set<String> names=new HashSet<>();
                for(String h:header) if(!h.isEmpty() && !names.add(h)) throw new IOException("Duplicate sample-sheet column: "+h);
                if(!names.contains("sample_id")) throw new IOException("Missing Sample_ID");
                for(String h:names) if(!Set.of("sample_id","sample_name","sample_project","lane","index","index2",
                    "sample_plate","sample_well","i7_index_id","i5_index_id","description").contains(h))
                    throw new IOException("Unsupported sample-sheet column: "+h);
                continue;
            }
            if(row.size()>header.size() && row.subList(header.size(),row.size()).stream().anyMatch(s->!s.isEmpty()))
                throw new IOException("Extra sample-sheet fields");
            String id=BclRun.identifier(field(header,row,"sample_id"));
            String name=field(header,row,"sample_name"),project=field(header,row,"sample_project");
            name=BclRun.identifier(name.isEmpty()?id:name);
            if(!project.isEmpty()) BclRun.identifier(project);
            if(Set.of("undetermined","all","unknown").contains(id.toLowerCase(Locale.ROOT)) || "undetermined".equalsIgnoreCase(name))
                throw new IOException("Reserved sample identifier: "+id);
            Sample sample=samples.get(id);
            if(sample==null) {sample=new Sample(id,name,project,samples.size()+1);samples.put(id,sample);}
            if(!sample.name.equals(name) || !sample.project.equals(project)) throw new IOException("Inconsistent sample name or project: "+id);
            String i7=field(header,row,"index").toUpperCase(Locale.ROOT),i5=field(header,row,"index2").toUpperCase(Locale.ROOT);
            if(!i7.isEmpty() || !i5.isEmpty()) {
                if(indexes.isEmpty() || !validIndex(i7,indexes.get(0)) ||
                   (indexes.size()==1 ? !i5.isEmpty() : !validIndex(i5,indexes.get(1))))
                    throw new IOException("Expected full-length literal index sequences for "+id);
            }
            String lane=field(header,row,"lane");
            int first=lane.isEmpty()?1:Integer.parseInt(lane),last=lane.isEmpty()?run.lanes():first;
            if(first<1 || last>run.lanes()) throw new IOException("Sample-sheet lane outside RunInfo");
            for(int n=first;n<=last;n++) lanes.computeIfAbsent(n,k->new ArrayList<>()).add(new Entry(sample,i7,i5));
        }
        if(samples.isEmpty()) throw new IOException("No samples in [Data]");
        if(!templateLengths.isEmpty() && !templateLengths.equals(run.reads().stream().filter(r->!r.index()).map(BclRun.Read::length).toList()))
            throw new IOException("[Reads] differs from RunInfo. Read masking and truncation require separate handling.");
        for(var entries:lanes.values()) for(int i=0;i<entries.size();i++) for(int j=0;j<i;j++) {
            Entry a=entries.get(i), b=entries.get(j);
            boolean duplicate=a.i7.equals(b.i7) && a.i5.equals(b.i5);
            boolean overlap=a.i7.isEmpty() || b.i7.isEmpty() ||
                (distance(a.i7,b.i7)<=2*mismatchI7 && distance(a.i5,b.i5)<=2*mismatchI5);
            if(duplicate || a.i7.isEmpty() || b.i7.isEmpty() || (overlap && !a.sample.equals(b.sample))) throw new IOException("Index collision between "+a.sample.id+" and "+b.sample.id+". Check indexes and mismatch tolerance.");
        }
    }
    Sample assign(List<Entry> entries,String i7,String i5) {
        if(entries.size()==1 && entries.get(0).i7.isEmpty()) return entries.get(0).sample;
        String matchI5=reverseI5?reverseComplement(i5):i5;
        for(Entry e:entries) if(distance(e.i7,i7)<=mismatchI7 && distance(e.i5,matchI5)<=mismatchI5) return e.sample;
        return UNKNOWN;
    }
    private static boolean validIndex(String seq,int length){return seq.length()==length && seq.matches("[ACGT]+");}
    private static int distance(String a,String b) {
        if(a.length()!=b.length()) return Integer.MAX_VALUE;
        int d=0;for(int i=0;i<a.length();i++) if(a.charAt(i)!=b.charAt(i)) d++;
        return d;
    }
    static String reverseComplement(String s) {
        StringBuilder b=new StringBuilder(s.length());
        for(int i=s.length()-1;i>=0;i--) b.append("TGCAN".charAt("ACGTN".indexOf(s.charAt(i))));
        return b.toString();
    }
    private static String field(List<String> header,List<String> row,String key) {
        int i=header.indexOf(key);return i==-1 || i>=row.size()?"":row.get(i);
    }
    static List<String> csv(String line) throws IOException {
        List<String> fields=new ArrayList<>();StringBuilder field=new StringBuilder();
        boolean quoted=false,ended=false;
        for(int i=0;i<line.length();i++) {
            char c=line.charAt(i);
            if(c=='"' && quoted && i+1<line.length() && line.charAt(i+1)=='"'){field.append('"');i++;}
            else if(c=='"' && quoted){quoted=false;ended=true;}
            else if(c=='"' && field.isEmpty() && !ended){quoted=true;}
            else if(c==',' && !quoted){fields.add(field.toString().strip());field.setLength(0);ended=false;}
            else if(c=='"' || ended) throw new IOException("Invalid quoted sample-sheet field");
            else field.append(c);
        }
        if(quoted) throw new IOException("Unterminated quoted sample-sheet field");
        fields.add(field.toString().strip());return fields;
    }
}
