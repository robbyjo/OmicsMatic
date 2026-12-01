/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Replay native censuses/tables from complete captured original output, without rerunning its HMM. */
final class ClusterBusterAudit {
    private ClusterBusterAudit() { }
    record Census(List<ClusterBusterInputs.Sequence> sequences,List<ClusterBusterInputs.Matrices> groups,Map<String,Object> metadata) { }
    static Census census(Path root,ClusterBusterData.Request r,boolean windows)throws IOException {
        var seqs=ClusterBusterInputs.sequences(root.resolve("inputs/sequences.fa"),r.bounds(),windows,Boolean.TRUE.equals(r.options().get("mask_lowercase")));
        long bases=0;for(var s:seqs)bases=Math.addExact(bases,s.bases());
        var groups=new ArrayList<ClusterBusterInputs.Matrices>();var groupMetadata=new ArrayList<Object>();long motifs=0,positions=0;
        for(int i=0;i<r.groups().size();i++){
            var matrices=ClusterBusterInputs.matrices(root.resolve("inputs/group-"+i+".cb"),r.bounds(),windows,ClusterBusterData.numeric(r.options().get("pseudocount"),0,Float.MAX_VALUE));groups.add(matrices);
            motifs=Math.addExact(motifs,matrices.motifs().size());positions=Math.addExact(positions,matrices.positions());
            if(motifs>r.bounds().motifs())throw new IOException("Whole declared motif population capacity exceeded; no group prefix admitted");
            groupMetadata.add(Map.of("index",i,"label",r.groups().get(i).label(),"motifs",matrices.motifs().stream().map(ClusterBusterInputs.Motif::metadata).toList(),"motif_positions",matrices.positions()));
        }
        long cells;try{cells=Math.multiplyExact(Math.multiplyExact(bases,positions),2);}catch(ArithmeticException e){throw new IOException("Whole scan-work population exceeds exact capacity arithmetic",e);}
        if(cells>r.bounds().scanCells())throw new IOException("Whole declared sequence/motif scan-cell capacity exceeded; no sampling or group prefix admitted");
        var metadata=new LinkedHashMap<String,Object>();metadata.put("source_system",windows?"Windows":"Linux");metadata.put("sequences",seqs.stream().map(ClusterBusterInputs.Sequence::metadata).toList());metadata.put("groups",groupMetadata);metadata.put("complete_sequence_bases",bases);metadata.put("complete_motifs",motifs);metadata.put("scan_cells",cells);
        metadata.put("identity_policy","Original full input headers retained as provenance. The original scanner uses first whitespace-delimited words. Duplicate source names remain distinct by positional index; no renaming or collapse.");
        metadata.put("normalization_policy","Original ASCII reader counts alphabetic sequence characters, skips comments/nonletters, maps non-ACGT letters to unknown and applies explicit lowercase masking. Original input bytes are retained unchanged. Ignored-nonletter counts exclude whitespace/comments.");
        return new Census(seqs,List.copyOf(groups),metadata);
    }
    static void preflight(Path root,ClusterBusterData.Request r,String system)throws IOException {
        Files.createDirectory(root.resolve("native"));writeJson(root.resolve("native/input-census.json"),census(root,r,system.equals("Windows")).metadata());
    }
    static void audit(Path root,ClusterBusterData.Request r,boolean create)throws IOException {
        var binding=ClusterBusterRuntime.binding(root.resolve("runtime-binding.json"),false);String system=text(binding.get("system"));
        var population=census(root,r,system.equals("Windows"));checkJson(root.resolve("native/input-census.json"),population.metadata(),false);
        var source=object(json(root.resolve("SOURCE-EXECUTION.json"),8_388_608));keys(source,"status","profile","source_system","source_commit","binary","group_count","sequence_count","options","original_source_patched","author_recipe_reproduced");
        if(!"COMPLETE_ORIGINAL_CLUSTERBUSTER_BATCH".equals(source.get("status"))||!ClusterBusterRuntime.PROFILE.equals(source.get("profile"))||!ClusterBusterRuntime.COMMIT.equals(source.get("source_commit"))||!system.equals(source.get("source_system"))||!Boolean.FALSE.equals(source.get("original_source_patched"))||!Boolean.FALSE.equals(source.get("author_recipe_reproduced")))throw new IOException("Original scanner execution scope differs");
        ClusterBusterRuntime.same(binding.get("binary"),source.get("binary"),"Executed source binary differs from captured binding");ClusterBusterRuntime.same(r.options(),source.get("options"),"Executed original options differ");
        if(integer(source.get("group_count"),0,1_000_000)!=r.groups().size()||integer(source.get("sequence_count"),0,1_000_000)!=population.sequences().size())throw new IOException("Incomplete original group/sequence population");
        int format=(int)integer(r.options().get("output_format"),0,5);long rows=0;var summaries=new ArrayList<Object>();
        for(int i=0;i<r.groups().size();i++){
            Path group=root.resolve("source/group-"+i);var sequences=population.sequences();
            var stderr=lines(group.resolve("worker/stderr.log"),r.bounds().readCapacity(),system);var observed=stderr.stream().filter(s->!s.isEmpty()).toList();
            var expected=sequences.stream().map(s->"Scanning "+s.sourceName()+" ("+s.bases()+" bp)...").toList();
            if(!observed.equals(expected))throw new IOException("Original verbose sequence trace differs; missing/additional records or source diagnostic: group "+i);
            var process=object(json(group.resolve("PROCESS.json"),8_388_608));if(integer(process.get("process_exit_code"),0,0)!=0)throw new IOException("Failed original worker cannot admit a result");
            var text=lines(group.resolve("worker/stdout.log"),r.bounds().readCapacity(),system);var output=new ArrayList<Object>();var seen=new HashSet<Integer>();var parents=new HashMap<String,long[]>();int rank=0;
            if(format<4){
                String joined=String.join("\n",text);
                if(!joined.contains("Sequence file: ../../../inputs/sequences.fa ("+sequences.size()+" sequences)")||!joined.contains("Matrix file: ../../../inputs/group-"+i+".cb ("+population.groups().get(i).motifs().size()+" matrices)"))throw new IOException("Original complete input footer differs");
            }
            var motifNames=new HashSet<String>();for(var m:population.groups().get(i).motifs())motifNames.add(m.sourceName());
            for(int lineIndex=0;lineIndex<text.size();lineIndex++){
                String line=text.get(lineIndex);
                if(format<4){
                    var row=new LinkedHashMap<String,Object>();row.put("line_index",lineIndex);row.put("text",line);
                    if(line.startsWith("Score: "))row.put("printed_score",finite(line.substring(7)));
                    String[] fields=line.split("\t",-1);
                    if((format==0||format==2)&&fields.length==6&&!line.startsWith("#")){finite(fields[4]);}
                    if((format==1||format==3)&&fields.length>1&&!line.startsWith("#")&&!line.startsWith(">")){
                        finite(fields[0]);long start=unsigned(fields[1]),end=unsigned(fields[2]);if(end<start)throw new IOException("Invalid original cluster coordinates");for(int k=format==1?3:4;k<fields.length;k++)finite(fields[k]);
                    }
                    output.add(row);rows++;
                }else{
                    if(line.isEmpty()||line.startsWith("#"))continue;
                    String[] fields=line.split("\t",-1);var row=new LinkedHashMap<String,Object>();row.put("source_line_index",lineIndex);row.put("original_fields",List.of(fields));
                    if(format==4){
                        if(fields.length!=4)throw new IOException("Incomplete original ranking row");int index=(int)unsigned(fields[2]);
                        if(index<0||index>=sequences.size()||!sequences.get(index).sourceName().equals(fields[0])||unsigned(fields[3])!=++rank)throw new IOException("Original zero-based ranking identity/rank differs");
                        row.put("sequence_index",index);row.put("printed_score",finite(fields[1]));seen.add(index);
                    }else{
                        if(fields.length!=16)throw new IOException("Incomplete original sixteen-field BED row");long ordinal=unsigned(fields[9]);if(ordinal<1||ordinal>sequences.size())throw new IOException("Original one-based BED sequence number differs");int index=(int)ordinal-1;
                        if(!sequences.get(index).sourceName().equals(fields[6]))throw new IOException("Original source identifier/position differs");
                        long start=unsigned(fields[7]),end=unsigned(fields[8]);if(start>end||end>sequences.get(index).bases())throw new IOException("Original relative BED coordinates exceed their complete sequence");
                        long genomicStart=unsigned(fields[1]),genomicEnd=unsigned(fields[2]);if(genomicStart>genomicEnd)throw new IOException("Original genomic coordinates wrap; no repaired coordinate admitted");
                        double score=finite(fields[4]);if(!List.of("+","-").contains(fields[5]))throw new IOException("Unsupported original BED strand");
                        String parent=index+"/"+fields[11];
                        if(fields[10].equals("cluster")){
                            if(parents.put(parent,new long[]{start,end})!=null)throw new IOException("Repeated original cluster within its positional sequence");seen.add(index);
                        }else if(fields[10].equals("motif")){
                            long[] span=parents.get(parent);if(span==null||start<span[0]||end>span[1]||!motifNames.contains(fields[3]))throw new IOException("Original motif identity/parent differs");finite(fields[14]);
                        }else throw new IOException("Unknown original BED record kind");
                        row.put("sequence_index",index);row.put("printed_score",score);row.put("record_kind",fields[10]);
                    }
                    output.add(row);rows++;
                }
                if(rows>r.bounds().outputRows())throw new IOException("Whole original output-row capacity exceeded; no completed prefix");
            }
            var summary=new LinkedHashMap<String,Object>();summary.put("group_index",i);summary.put("label",r.groups().get(i).label());summary.put("format",format);summary.put("source_rows_or_lines",output);summary.put("original_printed_score_significant_digits",3);
            summary.put("numeric_origin","Parsed original printed values; not unrounded internal HMM scores. Original byte output is retained separately.");summary.put("unreported_sequence_scores_inserted",false);summary.put("source_reexecuted_by_native_verify",false);
            if(format>=4){var absent=new ArrayList<Integer>();for(int k=0;k<sequences.size();k++)if(!seen.contains(k))absent.add(k);summary.put("sequence_indices_without_printed_clusters",absent);}
            checkJson(root.resolve("native/group-"+i+".json"),summary,create);summaries.add(Map.of("group_index",i,"output_entries",output.size()));
        }
        checkJson(root.resolve("native/SUMMARY.json"),Map.of("complete_groups",r.groups().size(),"complete_sequences",population.sequences().size(),"output_entries",rows,"groups",summaries,"original_hmm_reexecuted",false,"author_recipe_reproduced",false),create);
    }
    private static List<String> lines(Path path,int capacity,String system)throws IOException {
        String text=utf8(bytes(path,capacity));var rows=new ArrayList<String>();for(String line:text.split("\n",-1))rows.add(system.equals("Windows")&&line.endsWith("\r")?line.substring(0,line.length()-1):line);return rows;
    }
    private static double finite(String token)throws IOException {try{double value=Double.parseDouble(token);if(!Double.isFinite(value))throw new NumberFormatException();return value;}catch(NumberFormatException e){throw new IOException("Invalid/nonfinite original printed score; no repair: "+token,e);}}
    private static long unsigned(String token)throws IOException {try{long value=Long.parseLong(token);if(value<0||value>4_294_967_295L)throw new NumberFormatException();return value;}catch(NumberFormatException e){throw new IOException("Invalid original unsigned coordinate/index",e);}}
    private static void checkJson(Path path,Object expected,boolean create)throws IOException {
        byte[] raw=(NextflowJson.json(expected)+"\n").getBytes(StandardCharsets.UTF_8);
        if(create)Files.write(path,raw,StandardOpenOption.CREATE_NEW);else if(!Arrays.equals(raw,bytes(path,Integer.MAX_VALUE-1)))throw new IOException("Native input census/table semantic value differs: "+path.getFileName());
    }
}
