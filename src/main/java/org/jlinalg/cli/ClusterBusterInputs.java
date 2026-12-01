/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete input census for the original ASCII/text-mode scanner; no HMM substitution. */
final class ClusterBusterInputs {
    private ClusterBusterInputs() { }
    record Sequence(int index,String originalHeader,String sourceName,long bases,long ambiguousLetters,long maskedLowercaseLetters,long ignoredNonletters) {
        Map<String,Object> metadata(){var r=new LinkedHashMap<String,Object>();r.put("index",index);r.put("original_header",originalHeader);r.put("source_name",sourceName);r.put("bases",bases);r.put("ambiguous_letters",ambiguousLetters);r.put("masked_lowercase_letters",maskedLowercaseLetters);r.put("ignored_nonletters",ignoredNonletters);return r;}
    }
    record Motif(int index,String originalHeader,String sourceName,int width,float weight,float gap) {
        Map<String,Object> metadata(){var r=new LinkedHashMap<String,Object>();r.put("index",index);r.put("original_header",originalHeader);r.put("source_name",sourceName);r.put("width",width);r.put("weight_float32",weight);r.put("gap_float32",gap);return r;}
    }
    record Matrices(List<Motif> motifs,long positions) { }
    private static boolean space(char c){return c==' '||c=='\t'||c=='\r'||c=='\n'||c=='\f'||c==11;}
    private static boolean letter(char c){return c>='A'&&c<='Z'||c>='a'&&c<='z';}
    private static void check()throws IOException {if(Thread.currentThread().isInterrupted())throw new InterruptedIOException("Cluster-Buster input census interrupted; no completed prefix");}
    static String firstWord(String header){
        if(header==null)return "";int a=0;while(a<header.length()&&space(header.charAt(a)))a++;if(a==header.length())return header;
        int b=a;while(b<header.length()&&!space(header.charAt(b)))b++;return header.substring(a,b);
    }
    static List<Sequence> sequences(Path file,ClusterBusterData.Bounds b,boolean windows,boolean mask)throws IOException {
        var result=new ArrayList<Sequence>();String header=null;boolean present=false;
        long length=0,ambiguous=0,masked=0,ignored=0,total=0;
        try(var cursor=new Cursor(file,b.memberBytes(),windows)){while(cursor.peek()>=0){
            char c=(char)cursor.take();
            if(c=='>'){
                if(present){addSequence(result,header,length,ambiguous,masked,ignored,windows);total=Math.addExact(total,length);}
                header=cursor.line();
                present=true;length=ambiguous=masked=ignored=0;
            }else if(c=='#'){
                cursor.comment();
            }else if(letter(c)){
                present=true;length++;char upper=Character.toUpperCase(c);if("ACGT".indexOf(upper)<0)ambiguous++;
                if(mask&&c>='a'&&c<='z')masked++;
            }else if(!space(c))ignored++;
            if(length>b.sequenceBases()||total+length>b.totalBases()||result.size()>b.sequences())throw new IOException("Complete Cluster-Buster sequence/base capacity exceeded; no prefix admitted");
        }}
        if(present){addSequence(result,header,length,ambiguous,masked,ignored,windows);total=Math.addExact(total,length);}
        if(result.isEmpty())throw new IOException("No complete original FASTA records; no analysis admitted");
        if(result.size()>b.sequences()||total>b.totalBases())throw new IOException("Complete Cluster-Buster sequence population capacity exceeded");
        return List.copyOf(result);
    }
    private static void addSequence(List<Sequence> rows,String header,long length,long ambiguous,long masked,long ignored,boolean windows)throws IOException {
        if(length==0)throw new IOException("Original Cluster-Buster requires each sequence to be at least 1 bp long; no record prefix admitted");
        rows.add(new Sequence(rows.size(),header,firstWord(sourceHeader(header,windows)),length,ambiguous,masked,ignored));
    }
    private static String sourceHeader(String raw,boolean windows){return raw!=null&&windows&&raw.endsWith("\r")?raw.substring(0,raw.length()-1):raw;}
    private static final class Cursor implements AutoCloseable {
        private final InputStream input;private final long maximum;private final boolean windows;private int buffered=-2;private long count;
        Cursor(Path file,long maximum,boolean windows)throws IOException {this.input=new BufferedInputStream(Files.newInputStream(file,LinkOption.NOFOLLOW_LINKS),65536);this.maximum=maximum;this.windows=windows;}
        int peek()throws IOException {
            if(buffered==-2){if((count&65535)==0)check();buffered=input.read();if(buffered>=0){if(++count>maximum)throw new IOException("Complete original input byte capacity exceeded");if(buffered>127)throw new ClusterBusterData.Unavailable("Original scanner profile requires ASCII inputs; provide the exact supported encoding, without automatic rewriting");if(windows&&buffered==26)throw new IOException("Windows Ctrl-Z would terminate the original input early; no complete population admitted");}}return buffered;
        }
        int take()throws IOException {int value=peek();buffered=-2;return value;}
        void whitespace()throws IOException {while(peek()>=0&&space((char)peek()))take();}
        boolean end()throws IOException {whitespace();return peek()<0;}
        String line()throws IOException {var value=new StringBuilder();while(peek()>=0&&peek()!='\n')value.append((char)take());if(peek()=='\n')take();return value.toString();}
        void comment()throws IOException {while(peek()>=0&&take()!='\n'){/* Original comments are ignored without buffering their contents. */}}
        String token()throws IOException {whitespace();var value=new StringBuilder();while(peek()>=0&&!space((char)peek()))value.append((char)take());if(value.isEmpty())throw new IOException("Incomplete original four-value motif row; no prefix admitted");return value.toString();}
        @Override public void close()throws IOException {input.close();}
    }
    private static float number(String value)throws IOException {
        try{float x=Float.parseFloat(value);if(!Float.isFinite(x))throw new NumberFormatException();return x;}
        catch(NumberFormatException e){throw new IOException("Invalid/nonfinite original float32 matrix value; no repair: "+value,e);}
    }
    static Matrices matrices(Path file,ClusterBusterData.Bounds b,boolean windows,double pseudo)throws IOException {
        var motifs=new ArrayList<Motif>();String header=null;boolean titled=false;int width=0;float weight=1,gap=-1;long positions=0;
        try(var c=new Cursor(file,b.memberBytes(),windows)){while(!c.end()){
            check();char next=(char)c.peek();
            if(next=='>'){
                c.take();
                if(titled||width>0){add(motifs,header,width,weight,gap,b,windows);positions=Math.addExact(positions,width);width=0;weight=1;gap=-1;}
                header=c.line();titled=true;weight=1;
            }else if(next=='#'){
                c.take();
                String line=c.line().trim();if(!line.isEmpty()){
                    String[] parts=line.split("[\\x00-\\x20]+",3);
                    if(parts[0].equals("WEIGHT")||parts[0].equals("GAP")){
                        if(parts.length<2)throw new IOException("Incomplete original motif directive");float value=number(parts[1]);
                        if(parts[0].equals("WEIGHT"))weight=value;else gap=value;
                    }
                }
            }else{
                float sum=0;
                for(int i=0;i<4;i++){
                    float value=number(c.token());if(value<0)throw new IOException("Negative original motif frequency; no repaired model admitted");
                    float adjusted=value+(float)pseudo;sum+=adjusted;
                }
                if(!Float.isFinite(sum)||sum<=0)throw new IOException("Original motif row has nonfinite/zero float32 normalization mass");
                if(++width>b.motifWidth())throw new IOException("Complete motif-width capacity exceeded");
            }
        }}
        if(titled||width>0){add(motifs,header,width,weight,gap,b,windows);positions=Math.addExact(positions,width);}
        if(motifs.isEmpty())throw new IOException("No complete original motif matrices");
        float total=0;for(Motif m:motifs)total+=2*m.weight();if(!Float.isFinite(total)||total<=0)throw new IOException("Original total float32 motif weight is nonfinite/zero");
        return new Matrices(List.copyOf(motifs),positions);
    }
    private static void add(List<Motif> rows,String header,int width,float weight,float gap,ClusterBusterData.Bounds b,boolean windows)throws IOException {
        if(width==0||!Float.isFinite(weight)||weight<0)throw new IOException("Empty matrix or invalid original motif weight");
        if(rows.size()>=b.motifs())throw new IOException("Complete motif population capacity exceeded");
        rows.add(new Motif(rows.size(),header,firstWord(sourceHeader(header,windows)),width,weight,gap));
    }
}
