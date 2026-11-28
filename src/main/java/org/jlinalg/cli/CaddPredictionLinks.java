/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete disk-backed original-allele to literal source-result links, including source omissions and duplicate aliases. */
final class CaddPredictionLinks {
    private CaddPredictionLinks() { }
    record Limits(long fileBytes,long decodedCharacters,long outputBytes,long workspaceBytes,long alleles,long rows,int lineCharacters,long sortMemoryBytes,int sortParts) {
        Limits {if(fileBytes<1||decodedCharacters<1||outputBytes<1||workspaceBytes<1||alleles<1||rows<1||lineCharacters<256||lineCharacters>1000000)throw new IllegalArgumentException("Positive complete allele/result-link capacities required");new FastpSort.Limits(sortMemoryBytes,Math.addExact(Math.multiplyExact(lineCharacters,12),10000),Math.addExact(alleles,rows),sortParts);}
    }
    record Result(Path statuses,Path links,Map<String,Object> summary) { }
    private static final Set<String> BASIC=Set.of("physical_line","data_row","allele_index","original_id_hex","original_alt_hex","state");
    private static final Set<String> ELIGIBLE=Set.of("physical_line","data_row","allele_index","original_id_hex","original_alt_hex","state","prepared_fields_hex","prefix_trim","suffix_trim");

    static Result run(Path alleleLedger,Path finalBgzf,Path supplied,Limits limits,Runnable cancellation)throws IOException {
        Pin allelesBefore=pin(alleleLedger,limits.fileBytes(),cancellation),finalBefore=pin(finalBgzf,limits.fileBytes(),cancellation);
        Path root=supplied.toAbsolutePath().normalize();directory(root.getParent());if(root.startsWith(alleleLedger)||root.startsWith(finalBgzf)||alleleLedger.startsWith(root)||finalBgzf.startsWith(root))throw new IOException("New result-link scratch must be disjoint from original captures and ledgers");Files.createDirectory(root);
        long[] outputBytes={0},counts=new long[8];int lineMaximum=Math.addExact(Math.multiplyExact(limits.lineCharacters(),12),10000);
        FastpProcess.Check budget=()->{cancellation.run();long total=0;try(var paths=Files.walk(root)){for(var iterator=paths.iterator();iterator.hasNext();){Path file=iterator.next();if(Files.isSymbolicLink(file)||!file.toRealPath().equals(file))throw new IOException("Linked owned result-link scratch");if(Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS)){total=Math.addExact(total,Files.size(file));if(total>limits.workspaceBytes())throw new IOException("Whole result-link workspace capacity exceeded; no allele/result subset");}else if(!Files.isDirectory(file,LinkOption.NOFOLLOW_LINKS))throw new IOException("Nonregular owned result-link scratch");}}};
        Path candidates=root.resolve("candidates.tsv"),statusUnsorted=root.resolve("statuses-unsorted.tsv"),linksUnsorted=root.resolve("links-unsorted.tsv");
        try {
            try(var index=FastpSort.writer(candidates);var statuses=FastpSort.writer(statusUnsorted);var links=FastpSort.writer(linksUnsorted)){
                long previousPhysical=0,previousIndex=0;
                try(var reader=new Lines(alleleLedger,false,limits.decodedCharacters(),lineMaximum)){
                    for(String line;(line=reader.next())!=null;){
                        cancellation.run();if(++counts[0]>limits.alleles())throw new IOException("Complete original-allele link capacity exceeded");var event=object(NextflowParameters.parse(line,lineMaximum,100));
                        String state=text(event.get("state"));if(!event.keySet().equals(state.equals("ELIGIBLE")?ELIGIBLE:BASIC))throw new IOException("Original allele ledger schema/state differs");
                        long physical=integer(event.get("physical_line"),1,Long.MAX_VALUE),ordinal=integer(event.get("allele_index"),1,limits.alleles());integer(event.get("data_row"),1,Long.MAX_VALUE);
                        if(physical<previousPhysical||physical==previousPhysical&&ordinal!=previousIndex+1||physical!=previousPhysical&&ordinal!=1)throw new IOException("Original complete allele ledger order/index differs");previousPhysical=physical;previousIndex=ordinal;
                        decode(text(event.get("original_id_hex")));decode(text(event.get("original_alt_hex")));
                        if(state.equals("ELIGIBLE")){
                            var fields=strings(event.get("prepared_fields_hex"));if(fields.size()!=5||!decode(fields.get(2)).equals("."))throw new IOException("Source-prepared five-field identity differs");
                            String chrom=decode(fields.get(0)),pos=decode(fields.get(1)),ref=decode(fields.get(3)),alt=decode(fields.get(4));integer(event.get("prefix_trim"),0,Integer.MAX_VALUE);integer(event.get("suffix_trim"),0,Integer.MAX_VALUE);
                            String key=key(chrom,reportedPosition(pos),ref,alt);index.write(key+"\t0\t"+pad(physical)+"\t"+pad(ordinal)+"\t"+line+'\n');counts[1]++;
                        }else {
                            if(!Set.of("SOURCE_OMITS_NON_ACGT","SOURCE_OMITS_REF_EQUALS_ALT").contains(state))throw new IOException("Unassessable or unknown original allele state; no result inference");
                            status(statuses,event,"UNASSESSABLE_"+state,0,outputBytes,limits);counts[2]++;
                        }
                        if((counts[0]&127)==0){index.flush();statuses.flush();budget.verify();}
                    }
                }
                try(var reader=new Lines(finalBgzf,true,limits.decodedCharacters(),limits.lineCharacters())){
                    for(String line;(line=reader.next())!=null;){cancellation.run();if(line.startsWith("#"))continue;if(++counts[3]>limits.rows())throw new IOException("Complete source-reported row capacity exceeded");String[] f=line.split("\t",-1);
                        if(f.length<6||!reportedPosition(f[1]).equals(f[1]))throw new IOException("Original reported row has an invalid schema/noncanonical source integer coordinate; no inferred repair");
                        index.write(key(f[0],f[1],f[2],f[3])+"\t1\t"+pad(counts[3])+'\n');
                        if((counts[3]&127)==0){index.flush();budget.verify();}
                    }
                }
                index.flush();statuses.flush();budget.verify();var sorted=FastpSort.sort(candidates,root.resolve("match-sort"),sortLimits(limits,lineMaximum,Math.addExact(limits.alleles(),limits.rows())),budget,cancellation);
                if(sorted.records()!=counts[1]+counts[3])throw new IOException("Complete allele/result match index population differs");
                try(var reader=Files.newBufferedReader(sorted.path(),StandardCharsets.US_ASCII);var aliases=new RandomAccessFile(root.resolve("alias-spool.jsonl").toFile(),"rw")){
                    String pending=FastpSort.next(reader,lineMaximum);
                    while(pending!=null){
                        cancellation.run();String current=pending.substring(0,pending.indexOf('\t'));long start=aliases.length(),end=start,hits=0,aliasCount=0;
                        while(pending!=null&&pending.startsWith(current+"\t0\t")){
                            String[] fields=pending.split("\t",5);if(fields.length!=5)throw new IOException("Changed owned original-allele alias index");aliases.seek(end);aliases.write((fields[4]+'\n').getBytes(StandardCharsets.US_ASCII));end=aliases.getFilePointer();aliasCount++;pending=FastpSort.next(reader,lineMaximum);
                        }
                        while(pending!=null&&pending.startsWith(current+"\t1\t")){
                            if(aliasCount==0)throw new IOException("Original source reported a result without a literal prepared original-allele link: "+current);
                            String[] fields=pending.split("\t",-1);if(fields.length!=3)throw new IOException("Changed owned reported-result index");long sourceRow=Long.parseLong(fields[2]);hits++;
                            aliases.seek(start);while(aliases.getFilePointer()<end){var event=object(NextflowParameters.parse(aliasLine(aliases,lineMaximum),lineMaximum,100));
                                String row=integer(event.get("physical_line"),1,Long.MAX_VALUE)+"\t"+integer(event.get("data_row"),1,Long.MAX_VALUE)+"\t"+integer(event.get("allele_index"),1,Long.MAX_VALUE)+"\t"+sourceRow;
                                write(links,pad(integer(event.get("physical_line"),1,Long.MAX_VALUE))+"\t"+pad(integer(event.get("allele_index"),1,Long.MAX_VALUE))+"\t"+pad(sourceRow)+"\t"+row+'\n',outputBytes,limits);counts[4]=Math.addExact(counts[4],1);if((counts[4]&127)==0){links.flush();budget.verify();cancellation.run();}
                            }
                            pending=FastpSort.next(reader,lineMaximum);
                        }
                        aliases.seek(start);while(aliases.getFilePointer()<end){var event=object(NextflowParameters.parse(aliasLine(aliases,lineMaximum),lineMaximum,100));status(statuses,event,hits==0?"UNASSESSABLE_NO_ORIGINAL_REPORTED_RESULT":"LINKED_ORIGINAL_RESULT",hits,outputBytes,limits);counts[hits==0?5:6]++;}
                        if(pending!=null&&pending.startsWith(current+'\t'))throw new IOException("Unknown owned allele/result index kind");statuses.flush();links.flush();budget.verify();
                    }
                }
            }
            Path statuses=root.resolve("allele-status.jsonl"),links=root.resolve("result-links.tsv");
            finishSort(statusUnsorted,statuses,root.resolve("status-sort"),2,limits.alleles(),limits,lineMaximum,budget,cancellation);
            finishSort(linksUnsorted,links,root.resolve("link-sort"),3,Math.max(1,counts[4]),limits,lineMaximum,budget,cancellation);
            if(counts[0]!=counts[2]+counts[5]+counts[6]||counts[1]!=counts[5]+counts[6])throw new IOException("Complete original allele/report-link accounting differs");budget.verify();
            if(!allelesBefore.equals(pin(alleleLedger,limits.fileBytes(),cancellation))||!finalBefore.equals(pin(finalBgzf,limits.fileBytes(),cancellation)))throw new IOException("Original complete allele ledger or source result changed while linking");
            var summary=new LinkedHashMap<String,Object>();summary.put("status","COMPLETE_LITERAL_ORIGINAL_ALLELE_RESULT_LINKS_WITH_EXPLICIT_UNASSESSABLE_STATES");summary.put("original_alternate_alleles",counts[0]);summary.put("preparation_eligible_alleles",counts[1]);summary.put("source_omitted_during_preparation",counts[2]);summary.put("original_reported_rows",counts[3]);summary.put("result_links",counts[4]);summary.put("eligible_without_original_reported_result",counts[5]);summary.put("alleles_with_original_reported_results",counts[6]);summary.put("unassessable_alleles",counts[2]+counts[5]);summary.put("ids_genotypes_and_all_original_fields_retained_in_input_and_row_ledger",true);summary.put("source_position_integer_serialization_explicit",true);summary.put("contig_allele_and_identifier_alias_inference",false);summary.put("zero_negative_or_other_biological_inference_for_omissions",false);
            writeJson(root.resolve("COMPLETED.json"),summary);return new Result(statuses,links,summary);
        }catch(IOException|RuntimeException failure){try{writeJson(root.resolve("FAIL2.json"),Map.of("status","FAIL2_NO_COMPLETE_ALLELE_RESULT_LINKS","cause",failure.toString(),"required_action","Retain all original input, IDs, genotypes, allele ledgers and source outputs. Resolve the named integrity, literal-identifier, format or whole-population capacity cause. Never rename contigs, infer unreported scores or remove unmatched rows to pass."));}catch(IOException diagnostic){failure.addSuppressed(diagnostic);}throw failure;}
    }
    private static void status(Writer out,Map<?,?> event,String state,long hits,long[] bytes,Limits limits)throws IOException {
        var row=new LinkedHashMap<String,Object>();for(var item:event.entrySet())row.put(text(item.getKey()),item.getValue());row.put("preparation_state",row.remove("state"));row.put("result_state",state);row.put("original_reported_result_hits",hits);
        if(event.containsKey("prepared_fields_hex")){var fields=strings(event.get("prepared_fields_hex"));String pos=decode(fields.get(1)),reported=reportedPosition(pos);row.put("source_reported_position",reported);row.put("source_position_token_canonicalized",!pos.equals(reported));}
        write(out,pad(integer(event.get("physical_line"),1,Long.MAX_VALUE))+"\t"+pad(integer(event.get("allele_index"),1,Long.MAX_VALUE))+"\t"+NextflowJson.json(row)+'\n',bytes,limits);
    }
    private static String key(String chrom,String position,String ref,String alt)throws IOException {if(chrom.isEmpty()||ref.isEmpty()||alt.isEmpty())throw new IOException("Empty literal prepared/reported allele key");return hex(chrom)+'!'+pad(Long.parseLong(position))+'!'+hex(ref)+'!'+hex(alt);}
    private static String reportedPosition(String value)throws IOException {try{long position=Long.parseLong(value);if(position<1||position>Integer.MAX_VALUE)throw new NumberFormatException("range");return Long.toString(position);}catch(NumberFormatException invalid){throw new IOException("Unassessable source integer coordinate; no coordinate repair",invalid);}}
    private static String hex(String value){return HexFormat.of().formatHex(value.getBytes(StandardCharsets.ISO_8859_1));}
    private static String decode(String value)throws IOException {try{if(!value.matches("(?:[0-9a-f]{2})*"))throw new IllegalArgumentException("Noncanonical hex");return new String(HexFormat.of().parseHex(value),StandardCharsets.ISO_8859_1);}catch(IllegalArgumentException invalid){throw new IOException("Original byte-preserving ledger identity differs",invalid);}}
    private static String pad(long value){String raw=Long.toString(value);return "00000000000000000000".substring(raw.length())+raw;}
    private static void write(Writer writer,String value,long[] count,Limits limits)throws IOException {if(value.length()>limits.outputBytes()-count[0])throw new IOException("Complete allele/result-link output capacity exceeded; no truncated links");count[0]+=value.length();writer.write(value);}
    private static FastpSort.Limits sortLimits(Limits limits,int lineMaximum,long records){return new FastpSort.Limits(limits.sortMemoryBytes(),lineMaximum,Math.max(1,records),limits.sortParts());}
    private static void finishSort(Path input,Path target,Path scratch,int keys,long records,Limits limits,int lineMaximum,FastpProcess.Check budget,Runnable cancellation)throws IOException {
        var sorted=FastpSort.sort(input,scratch,sortLimits(limits,lineMaximum,records),budget,cancellation);
        try(var reader=Files.newBufferedReader(sorted.path(),StandardCharsets.US_ASCII);var writer=FastpSort.writer(target)){if(keys==3)writer.write("physical_line\tdata_row\tallele_index\toriginal_reported_row\n");for(String line;(line=FastpSort.next(reader,lineMaximum))!=null;){cancellation.run();int offset=-1;for(int i=0;i<keys;i++){offset=line.indexOf('\t',offset+1);if(offset<0)throw new IOException("Changed owned result-link output sort key");}writer.write(line.substring(offset+1));writer.write('\n');} }budget.verify();
    }
    private static String aliasLine(RandomAccessFile file,int maximum)throws IOException {var text=new StringBuilder();for(int c;(c=file.read())!=-1;){if(c=='\n')return text.toString();if(c<32||c>126||text.length()==maximum)throw new IOException("Changed or oversized owned complete allele alias");text.append((char)c);}throw new IOException("Unterminated owned complete allele alias");}
    private static final class Lines implements AutoCloseable {
        private final Reader reader;private final long maximum;private final int lineMaximum;private long count;
        Lines(Path file,boolean compressed,long maximum,int lineMaximum)throws IOException {InputStream input=Files.newInputStream(file);try{if(compressed)input=new GZIPInputStream(input,65536);reader=new BufferedReader(new InputStreamReader(input,StandardCharsets.ISO_8859_1));}catch(IOException|RuntimeException error){input.close();throw error;}this.maximum=maximum;this.lineMaximum=lineMaximum;}
        String next()throws IOException {var text=new StringBuilder();for(int c;(c=reader.read())!=-1;){if(++count>maximum)throw new IOException("Complete allele/result decoded-character capacity exceeded");if(c=='\n')return text.toString();if(text.length()==lineMaximum)throw new IOException("Complete allele/result line capacity exceeded");text.append((char)c);}return text.isEmpty()?null:text.toString();}
        public void close()throws IOException {reader.close();}
    }
}
