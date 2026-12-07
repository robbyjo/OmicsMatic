/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.splicing;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.splicing.SuppaEventFinder.Kind;

/** Writes release 2.3 SUPPA IOE/IOI and visualization GTF from transcript exon models. */
public final class SuppaEventGenerator {
    private SuppaEventGenerator() {}
    private static final String IOE_HEADER = "seqname\tgene_id\tevent_id\talternative_transcripts\ttotal_transcripts\n";
    private static final String IOI_HEADER = "seqname\tgene_id\tisoform_id\tinclusion_transcripts\ttotal_transcripts\n";

    public static Map<String,Object> generate(BufferedReader in, String inputName, Path dir, String format,
                                               Set<String> events, boolean variable, int threshold,
                                               boolean pool, int exonLength) throws IOException {
        var annotation = SuppaEventAnnotation.read(in);
        if (pool) annotation.pool();
        var counts = counts(annotation);
        if (format.equals("ioi")) {
            counts.put("isoform_rows",writeIsoforms(dir,annotation.genes.entrySet(),false));
            return counts;
        }
        if (!format.equals("ioe")) throw new IllegalArgumentException("Choose format ioe or ioi.");
        var kinds = new ArrayList<Kind>();
        for (String group : events) switch (group) {
            case "SE","MX","RI" -> kinds.add(Kind.valueOf(group));
            case "SS" -> kinds.addAll(List.of(Kind.RIGHT_SITE,Kind.LEFT_SITE));
            case "FL" -> kinds.addAll(List.of(Kind.FIRST,Kind.LAST));
            default -> throw new IllegalArgumentException("Unknown event group "+group);
        }
        if (kinds.isEmpty()) throw new IllegalArgumentException("Select at least one event group.");
        String boundary = variable ? "variable_"+threshold : "strict";
        var rows = new LinkedHashMap<String,Integer>();
        try (Outputs files = new Outputs()) {
            for (Kind kind:kinds) for (String strand:List.of("+","-")) {
                String type = label(kind,strand);
                if (rows.containsKey(type)) continue;
                rows.put(type,0);
                String stem="events_"+type+"_"+boundary;
                files.open(type,dir.resolve(stem+".ioe"),dir.resolve(stem+".gtf"));
            }
            for (var axis:annotation.genes.entrySet()) for (var gene:axis.getValue().values()) {
                if (gene.transcripts.size()<2) continue;
                var finder=new SuppaEventFinder(gene,variable);
                String strand=axis.getKey().strand(), chr=axis.getKey().chr();
                for (Kind kind:kinds) {
                    String type=label(kind,strand);
                    for (var event:finder.find(kind,threshold)) {
                        var total=new TreeSet<>(event.positive);
                        total.addAll(event.negative);
                        String id=type+":"+chr+":"+coordinates(kind,variable,event.coords)+":"+strand;
                        files.ioe.get(type).write(String.join("\t",chr,gene.id,gene.id+";"+id,
                                String.join(",",variable ? event.positive.stream().sorted().toList() : event.positive),String.join(",",total))+"\n");
                        writeTrack(files.gtf.get(type),chr,inputName,strand,id,kind,event.coords,variable,exonLength);
                        rows.compute(type,(t,count)->count+1);
                    }
                }
            }
        }
        counts.put("event_rows",rows);
        return counts;
    }

    /** The original psiPerIsoform splits disconnected loci, with per-gene sums in transcript-span order. */
    public static Map<String,Object> isoformDefinitions(BufferedReader in, String inputName, Path dir) throws IOException {
        var annotation = SuppaEventAnnotation.read(in);
        annotation.splitLoci();
        var counts = counts(annotation);
        counts.put("annotation",inputName);
        // The original nested dictionaries iterate chromosomes first, including interleaved GTF files.
        var grouped = new LinkedHashMap<String,List<Map.Entry<SuppaEventAnnotation.Axis,Map<String,SuppaEventAnnotation.Gene>>>>();
        for (var group : annotation.genes.entrySet()) {
            grouped.computeIfAbsent(group.getKey().chr(), ignored -> new ArrayList<>()).add(group);
        }
        counts.put("isoform_rows",writeIsoforms(dir,grouped.values().stream().flatMap(Collection::stream).toList(),true));
        return counts;
    }

    private static Map<String,Object> counts(SuppaEventAnnotation annotation) {
        var counts = new LinkedHashMap<String,Object>();
        counts.put("input_exon_rows",annotation.exonRows);
        counts.put("skipped_gtf_rows",annotation.skippedRows);
        counts.put("gene_groups",annotation.genes.values().stream().mapToLong(Map::size).sum());
        return counts;
    }

    private static int writeIsoforms(Path dir,
            Iterable<Map.Entry<SuppaEventAnnotation.Axis,Map<String,SuppaEventAnnotation.Gene>>> groups,
            boolean sortedOutput) throws IOException {
        int rows = 0;
        try (var output = Files.newBufferedWriter(dir.resolve("events.ioi"))) {
            output.write(IOI_HEADER);
            for (var axis : groups) for (var gene : axis.getValue().values()) {
                var ordered = gene.ordered().stream().map(tx -> tx.id).toList();
                String total = String.join(",",ordered);
                for (String id : sortedOutput ? ordered : gene.transcripts.keySet()) {
                    output.write(String.join("\t",axis.getKey().chr(),gene.id,gene.id+";"+id,id,total)+"\n");
                    rows++;
                }
            }
        }
        return rows;
    }

    private static String label(Kind k,String strand) {
        boolean plus=strand.equals("+");
        return switch(k) {
            case RIGHT_SITE -> plus?"A5":"A3";
            case LEFT_SITE -> plus?"A3":"A5";
            case FIRST -> plus?"AF":"AL";
            case LAST -> plus?"AL":"AF";
            default -> k.name();
        };
    }
    private static String coordinates(Kind k, boolean variable, List<Integer> c) {
        String pattern=switch(k) {
            case SE -> "-:-";
            case MX -> "-:-:-:-";
            case RI -> variable?"-":":-:";
            case RIGHT_SITE,LEFT_SITE -> variable?":":"-:-";
            case FIRST -> ":-::-";
            case LAST -> "-::-:";
        };
        var result=new StringBuilder(c.get(0).toString());
        for(int i=1;i<c.size();i++) result.append(pattern.charAt(i-1)).append(c.get(i));
        return result.toString();
    }

    /** These are visualization exons, including the original alternative1/alternative2 labels. */
    private static void writeTrack(Writer out,String chr,String source,String strand,String id,Kind kind,
                                   List<Integer> coords,boolean variable,int edge) throws IOException {
        long[] c=coords.stream().mapToLong(Integer::longValue).toArray();
        var rows=new ArrayList<long[]>();
        switch (kind) {
            case SE -> {
                intervals(rows,2,c[0]-edge,c[0],c[3],c[3]+edge);
                intervals(rows,1,c[0]-edge,c[0],c[1],c[2],c[3],c[3]+edge);
            }
            case MX -> {
                intervals(rows,1,c[0]-edge,c[0],c[1],c[2],c[7],c[7]+edge);
                intervals(rows,2,c[0]-edge,c[0],c[5],c[6],c[7],c[7]+edge);
            }
            case RI -> {
                if(variable) {
                    intervals(rows,2,c[0]-edge,c[0],c[1],c[1]+edge);
                    intervals(rows,1,c[0],c[1]);
                } else {
                    intervals(rows,2,c[0],c[1],c[2],c[3]);
                    intervals(rows,1,c[0],c[3]);
                }
            }
            case RIGHT_SITE -> {
                if(variable) {
                    intervals(rows,1,c[0]-edge,c[1]); intervals(rows,2,c[0]-edge,c[0]);
                } else {
                    intervals(rows,1,c[2]-edge,c[0],c[1],c[1]+edge);
                    intervals(rows,2,c[2]-edge,c[2],c[3],c[3]+edge);
                }
            }
            case LEFT_SITE -> {
                if(variable) {
                    intervals(rows,1,c[0],c[1]+edge); intervals(rows,2,c[0],c[1]+edge);
                } else {
                    intervals(rows,1,c[0]-edge,c[0],c[1],c[3]+edge);
                    intervals(rows,2,c[0]-edge,c[0],c[3],c[3]+edge);
                }
            }
            case FIRST -> {
                intervals(rows,1,c[0],c[1],c[2],c[2]+edge);
                intervals(rows,2,c[3],c[4],c[5],c[5]+edge);
            }
            case LAST -> {
                intervals(rows,2,c[0]-edge,c[0],c[1],c[2]);
                intervals(rows,1,c[0]-edge,c[0],c[4],c[5]);
            }
        }
        for(long[] row:rows) {
            out.write(chr+"\t"+source+"\texon\t"+row[1]+"\t"+row[2]+"\t.\t"+strand+
                    "\t.\tgene_id \""+id+"\"; transcript_id \""+id+":alternative"+row[0]+"\";\n");
        }
    }
    private static void intervals(List<long[]> rows,int form,long... pairs) {
        for(int i=0;i<pairs.length;i+=2) rows.add(new long[]{form,pairs[i],pairs[i+1]});
    }
    private static final class Outputs implements Closeable {
        final Map<String,BufferedWriter> ioe=new LinkedHashMap<>(), gtf=new LinkedHashMap<>();
        void open(String type,Path ioPath,Path trackPath) throws IOException {
            var io=Files.newBufferedWriter(ioPath); ioe.put(type,io); io.write(IOE_HEADER);
            var track=Files.newBufferedWriter(trackPath); gtf.put(type,track); track.write("track name="+type+" visibility=2\n");
        }
        public void close() throws IOException {
            IOException first=null;
            for(var bucket:List.of(ioe,gtf)) for (var writer:bucket.values()) {
                try { writer.close(); } catch(IOException e) { if(first==null) first=e; else first.addSuppressed(e); }
            }
            if(first!=null) throw first;
        }
    }
}
