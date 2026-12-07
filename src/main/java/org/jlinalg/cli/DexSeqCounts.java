/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import org.jlinalg.sequence.Deseq2SizeFactors;
import static org.jlinalg.cli.DexSeqTables.*;

/** DEXSeqDataSet count construction and DEXSeqDataSetFromHTSeq bin naming. */
final class DexSeqCounts {
    private DexSeqCounts() { }
    static void run(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String kind=choose(o,"counts","count-files");
        Matrix m=kind.equals("counts")?matrix(input(o,kind),false):htseq(input(o,kind),manifest);
        Matrix alt=o.containsKey("alternative-counts")?matrix(input(o,"alternative-counts"),false):null;
        if(alt!=null && (!alt.samples().equals(m.samples()) || alt.rows().size()!=m.rows().size()))
            throw new IllegalArgumentException("Alternative counts must have the same samples and feature rows as counts");
        boolean round=FollowupSupport.bool(o,"round-counts",false);
        boolean normalize=FollowupSupport.bool(o,"normalize",false);
        int n=m.rows().size(), samples=m.samples().size();
        int[][] counts=new int[n][samples];
        List<Id> ids=new ArrayList<>(n);
        Set<Id> unique=new HashSet<>(); Map<String,long[]> sums=new HashMap<>();
        int renamed=0;
        for(int i=0;i<n;i++) {
            Row row=m.rows().get(i); Id raw=row.id();
            Id clean=new Id(clean(raw.gene()),clean(raw.feature()));
            if(!raw.equals(clean)) renamed++;
            if(!unique.add(clean)) throw new IllegalArgumentException("Gene and feature IDs collide after DEXSeq removed spaces and colons: "+clean);
            ids.add(clean);
            long[] sum=sums.computeIfAbsent(clean.gene(),k->new long[samples]);
            for(int j=0;j<samples;j++) {
                counts[i][j]=count(row.values()[j],round);
                sum[j]+=counts[i][j];
            }
        }
        if(renamed>0) warnings.add("DEXSeq removed spaces or colons from "+renamed+" gene/feature identifier pairs. See feature-summary.tsv.");
        try(var w=Files.newBufferedWriter(dir.resolve("counts.tsv"));
                var other=Files.newBufferedWriter(dir.resolve("other-counts.tsv"));
                var info=Files.newBufferedWriter(dir.resolve("feature-summary.tsv"))) {
            header(w,m.samples());header(other,m.samples());
            info.write("gene_id\tfeature_id\tinput_gene_id\tinput_feature_id\texonBaseMean\texonBaseVar\n");
            for(int i=0;i<n;i++) {
                Id id=ids.get(i),raw=m.rows().get(i).id();
                if(alt!=null && !alt.rows().get(i).id().equals(raw))
                    throw new IllegalArgumentException("Alternative count row order differs at "+raw);
                int[] others=new int[samples];
                long[] sum=sums.get(id.gene());
                for(int j=0;j<samples;j++) {
                    long v=alt==null?sum[j]-counts[i][j]:count(alt.rows().get(i).values()[j],round);
                    if(v>Integer.MAX_VALUE) throw new IllegalArgumentException("Other-feature counts exceed R integer range for "+id);
                    others[j]=(int)v;
                }
                write(w,id,counts[i]);write(other,id,others);
                double mean=Arrays.stream(counts[i]).asLongStream().sum()/(double)samples;
                double ss=0; for(int x:counts[i]) ss+=(x-mean)*(x-mean);
                info.write(id.gene()+"\t"+id.feature()+"\t"+raw.gene()+"\t"+raw.feature()+"\t"+number(mean)+"\t"+number(ss/(samples-1))+"\n");
            }
        }
        if(o.containsKey("flattened-gff")) annotate(input(o,"flattened-gff"),m,dir);
        if(normalize) {
            long entries=(long)n*samples;
            var limits=new Deseq2SizeFactors.Limits(entries,Math.multiplyExact(4L,entries),Math.max(n,samples));
            var result=Deseq2SizeFactors.estimate(counts,Deseq2SizeFactors.Type.RATIO,null,null,limits,
                    Thread.currentThread()::isInterrupted);
            warnings.addAll(result.warnings()); double[] factors=result.factors();
            try(var out=Files.newBufferedWriter(dir.resolve("size-factors.tsv"));
                    var norm=Files.newBufferedWriter(dir.resolve("normalized-counts.tsv"))) {
                out.write("sample_id\tsizeFactor\n");header(norm,m.samples());
                for(int j=0;j<samples;j++) out.write(m.samples().get(j)+"\t"+number(factors[j])+"\n");
                for(int i=0;i<n;i++) {
                    double[] values=new double[samples];
                    for(int j=0;j<samples;j++) values[j]=counts[i][j]/factors[j];
                    write(norm,ids.get(i),values,false);
                }
            }
        }
        manifest.put("features",n);manifest.put("genes",sums.size());manifest.put("samples",samples);
        manifest.put("renamed_identifier_pairs",renamed);
    }

    private static String clean(String s) {return id(s.replace(" ","").replace(":",""));}
    private static int count(double x,boolean round) {
        double v=round?Math.rint(x):x;
        if(x<0 || v!=Math.rint(v) || v>Integer.MAX_VALUE)
            throw new IllegalArgumentException("Expected nonnegative R integer count; use --round-counts true for the P201 estimated-count profile: "+x);
        return (int)v;
    }
    private static Matrix htseq(Path list,Map<String,Object> manifest) throws IOException {
        List<String> samples=new ArrayList<>(); List<Path> paths=new ArrayList<>(); Map<String,String> hashes=new LinkedHashMap<>();
        try(var r=FollowupSupport.textReader(list)) {
            Header h=new Header(r.readLine());int si=h.find("sample_id"),pi=h.find("path");
            for(String l;(l=r.readLine())!=null;) {
                String[] f=h.row(l); String sample=id(f[si]);Path path=list.toAbsolutePath().getParent().resolve(id(f[pi])).normalize();
                if(hashes.putIfAbsent(sample,FollowupSupport.hash(path))!=null) throw new IllegalArgumentException("Duplicate sample "+sample);
                samples.add(sample);paths.add(path);
            }
        }
        if(samples.isEmpty()) throw new IllegalArgumentException("No sample count files");
        List<String> labels=new ArrayList<>(); List<Row> rows=new ArrayList<>(); Set<Id> seen=new HashSet<>();
        for(int j=0;j<paths.size();j++) {
            int all=0, retained=0;
            try(var r=FollowupSupport.textReader(paths.get(j))) {
                for(String l;(l=r.readLine())!=null;) {
                    int comment=l.indexOf('#'); if(comment>=0) l=l.substring(0,comment);
                    if(l.isBlank()) continue;
                    String[] f=l.strip().split("\\s+");
                    if(f.length!=2) throw new IllegalArgumentException("Expected two HTSeq columns in "+paths.get(j));
                    if(j==0) labels.add(f[0]);
                    else if(all>=labels.size() || !labels.get(all).equals(f[0]))
                        throw new IllegalArgumentException("Count files have differing feature ID order in "+paths.get(j));
                    all++;
                    if(f[0].startsWith("_")) continue;
                    if(j==0) {
                        String[] parts=f[0].split(":",-1);
                        if(parts.length<2) throw new IllegalArgumentException("Expected group:bin in "+f[0]);
                        Id key=new Id(id(parts[0]),"E"+id(parts[1]));
                        if(!seen.add(key)) throw new IllegalArgumentException("Duplicate HTSeq bin "+key);
                        rows.add(new Row(key,new double[samples.size()]));
                    }
                    rows.get(retained++).values()[j]=value(f[1],false);
                }
            }
            if(all!=labels.size()) throw new IllegalArgumentException("Count files have differing numbers of feature IDs");
        }
        if(rows.isEmpty()) throw new IllegalArgumentException("No exonic bins in the HTSeq count files");
        manifest.put("count_file_sha256",hashes);
        return new Matrix(samples,rows);
    }
    private static final Pattern ATTR=Pattern.compile("(?:^|;)\\s*([\\w.-]+)(?:\\s+|=)\\s*\"?([^\";]*?)\"?\\s*(?=;|$)");
    private static void annotate(Path path,Matrix m,Path dir) throws IOException {
        Map<Id,String> bins=new HashMap<>();Set<Id> wanted=new HashSet<>();
        for(Row row:m.rows()) wanted.add(row.id());
        try(var r=FollowupSupport.textReader(path)) {
            for(String l;(l=r.readLine())!=null;) {
                if(l.startsWith("#") || l.isBlank()) continue;
                String[] f=split(l);
                if(f.length!=9) throw new IllegalArgumentException("Expected nine GFF fields");
                if(!f[2].equals("exonic_part")) continue;
                var attrs=new HashMap<String,String>();var matcher=ATTR.matcher(f[8]);
                while(matcher.find()) attrs.put(matcher.group(1),matcher.group(2));
                if(!attrs.containsKey("gene_id") || !attrs.containsKey("exonic_part_number")) throw new IllegalArgumentException("Missing exon-bin GFF attributes");
                Id key=new Id(attrs.get("gene_id"),"E"+attrs.get("exonic_part_number"));
                if(wanted.contains(key)) {
                    int start=Integer.parseInt(f[3]),end=Integer.parseInt(f[4]);
                    if(start<1 || end<start) throw new IllegalArgumentException("Invalid GFF interval for "+key);
                    bins.putIfAbsent(key,String.join("\t",f[0],f[3],f[4],f[6].equals(".")?"*":f[6],attrs.getOrDefault("transcripts","")));
                }
            }
        }
        try(var w=Files.newBufferedWriter(dir.resolve("ranges.tsv"))) {
            w.write("gene_id\tfeature_id\tchromosome\tstart\tend\tstrand\ttranscripts\n");
            for(Row row:m.rows()) {
                Id id=row.id(); String fields=bins.get(id);
                if(fields==null) throw new IllegalArgumentException("Flattened GFF lacks count bin "+id);
                w.write(id.gene()+"\t"+id.feature()+"\t"+fields+"\n");
            }
        }
    }
}
