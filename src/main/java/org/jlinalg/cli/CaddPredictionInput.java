/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.jlinalg.genetics.CaddVariantPreparation;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original-input ledger and source VCF2vepVCF + C-locale sort/uniq representation. No reference checking or scoring. */
final class CaddPredictionInput {
    private CaddPredictionInput() { }
    record Limits(long inputBytes,long decodedCharacters,long outputBytes,long workspaceBytes,long lines,
                  long alleles,int lineCharacters,long sortMemoryBytes,int maximumParts) {
        Limits {
            if(inputBytes<1||decodedCharacters<1||outputBytes<1||workspaceBytes<1||lines<1||alleles<1||lineCharacters<256||lineCharacters>1000000)throw new IllegalArgumentException("Positive complete CADD input/ledger capacities required");
            new FastpSort.Limits(sortMemoryBytes,Math.addExact(Math.multiplyExact(lineCharacters,8),128),Math.addExact(lines,alleles),maximumParts);
        }
    }
    record Statistics(long physicalLines,long dataRows,long headerLines,long metadataLines,long malformedSourceOmittedRows,
                      long alternateAlleles,long eligibleAlleles,long sourceOmittedAlleles,long rowsWithTrailingFields,
                      long rowsWithGenotypeColumns,long generatedHeaders,long preparedUniqueRows,long collapsedDuplicateRows,long decodedCharacters) { }
    record Result(Path prepared,Path originalRows,Path alleleLedger,Statistics statistics) { }
    static Result prepare(Path original,Path newScratch,Limits limits,Runnable cancellation)throws IOException {
        Pin before=pin(original,limits.inputBytes(),cancellation);Path root=newScratch.toAbsolutePath().normalize();directory(root.getParent());Files.createDirectory(root);
        long[] count=new long[14],written={0};
        FastpProcess.Check budget=()->{cancellation.run();long total=0;try(var files=Files.walk(root)){for(var iterator=files.iterator();iterator.hasNext();){Path p=iterator.next();if(Files.isSymbolicLink(p)||!p.toRealPath().equals(p))throw new IOException("Linked owned CADD input scratch");if(Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)){total=Math.addExact(total,Files.size(p));if(total>limits.workspaceBytes())throw new IOException("Complete CADD input scratch capacity exceeded; no input subset");}else if(!Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))throw new IOException("Nonregular owned CADD input scratch");}}};
        Path rows=root.resolve("original-rows.jsonl"),alleles=root.resolve("alleles.jsonl"),encoded=root.resolve("source-candidates.tsv"),prepared=root.resolve("prepared.vcf");
        try {
            try(var raw=new BufferedInputStream(Files.newInputStream(original));var input=decoded(raw);var reader=new BufferedReader(new InputStreamReader(input,StandardCharsets.ISO_8859_1));
                var rowWriter=Files.newBufferedWriter(rows,StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW);var alleleWriter=Files.newBufferedWriter(alleles,StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW);var candidates=Files.newBufferedWriter(encoded,StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW)){
                for(String line;(line=next(reader,limits,count))!=null;){
                    cancellation.run();if(++count[0]>limits.lines())throw new IOException("Complete CADD physical input-line capacity exceeded; no discarded suffix");
                    String[] fields=line.split("\t",-1);String kind;
                    boolean header=asciiUpper(line).startsWith("#CHROM");
                    if(header){
                        kind="SOURCE_HEADER_FIRST_FIVE_FIELDS";count[2]++;String[] h=stripWhitespace(line).split("[ \\t\\r\\f\\u000b]+");
                        if(h.length<5)throw new IOException("Source emits an incomplete #CHROM header; retain original input and admit no complete analysis");
                        String sourceHeader=String.join("\t",Arrays.copyOf(h,5));candidates.write(key(sourceHeader,true));candidates.write('\n');count[10]++;
                    }else if(line.startsWith("#")){kind="SOURCE_METADATA_OMITTED";count[3]++;}
                    else if(fields.length<5){kind="SOURCE_OMITS_MALFORMED_ROW";count[1]++;count[4]++;}
                    else {kind="ORIGINAL_DATA_ROW";count[1]++;if(fields.length>5)count[8]++;if(fields.length>9)count[9]++;}
                    var originalRow=new LinkedHashMap<String,Object>();originalRow.put("physical_line",count[0]);originalRow.put("data_row",line.startsWith("#")?null:count[1]);originalRow.put("kind",kind);originalRow.put("line_hex",hex(line));
                    var fieldBytes=new ArrayList<String>();for(String field:fields)fieldBytes.add(hex(field));originalRow.put("fields_hex",fieldBytes);jsonLine(rowWriter,originalRow,written,limits);
                    if(kind.equals("ORIGINAL_DATA_ROW")){
                        String reference=asciiUpper(fields[3]);String[] alternatives=fields[4].split(",",-1);
                        for(int index=0;index<alternatives.length;index++){
                            if(++count[5]>limits.alleles())throw new IOException("Complete original CADD alternate-allele capacity exceeded; no ALT subset");String alternate=asciiUpper(alternatives[index]),state;CaddVariantPreparation.Prepared value=null;
                            if(!nucleotides(reference)||!nucleotides(alternate))state="SOURCE_OMITS_NON_ACGT";
                            else if(reference.equals(alternate))state="SOURCE_OMITS_REF_EQUALS_ALT";
                            else if(reference.isEmpty()||alternate.isEmpty())state="UNASSESSABLE_SOURCE_EMITS_EMPTY_ALLELE";
                            else {value=CaddVariantPreparation.prepare(fields[0],fields[1],fields[3],alternate,true);state=value.state();}
                            var event=new LinkedHashMap<String,Object>();event.put("physical_line",count[0]);event.put("data_row",count[1]);event.put("allele_index",index+1);event.put("original_id_hex",hex(fields[2]));event.put("original_alt_hex",hex(alternatives[index]));event.put("state",state);
                            if(value!=null){event.put("prepared_fields_hex",List.of(hex(value.chromosome()),hex(value.position()),hex("."),hex(value.reference()),hex(value.alternate())));event.put("prefix_trim",value.prefixTrim());event.put("suffix_trim",value.suffixTrim());}
                            jsonLine(alleleWriter,event,written,limits);
                            if(state.startsWith("UNASSESSABLE"))throw new IOException("Original CADD preparation emits an empty allele; no invented base, dropped allele or complete analysis");
                            if(value!=null&&value.eligible()){String source=value.chromosome()+'\t'+value.position()+"\t.\t"+value.reference()+'\t'+value.alternate();candidates.write(key(source,false));candidates.write('\n');count[6]++;}
                            else count[7]++;
                        }
                    }
                    if((count[0]&127)==0){rowWriter.flush();alleleWriter.flush();candidates.flush();budget.verify();}
                }
            }
            budget.verify();var sorted=FastpSort.sort(encoded,root.resolve("sort"),new FastpSort.Limits(limits.sortMemoryBytes(),Math.addExact(Math.multiplyExact(limits.lineCharacters(),8),128),Math.addExact(limits.lines(),limits.alleles()),limits.maximumParts()),budget,cancellation);
            if(sorted.records()!=count[6]+count[10])throw new IOException("Source preparation candidate population changed during complete sorting");
            try(var input=Files.newBufferedReader(sorted.path(),StandardCharsets.US_ASCII);var writer=Files.newBufferedWriter(prepared,StandardCharsets.ISO_8859_1,StandardOpenOption.CREATE_NEW)){
                String previous=null;for(String line;(line=input.readLine())!=null;){cancellation.run();String[] fields=line.split("\t",-1);if(fields.length!=5)throw new IOException("Changed owned CADD preparation sort key");String source=new String(HexFormat.of().parseHex(fields[4]),StandardCharsets.ISO_8859_1);
                    if(!key(source,asciiUpper(source).startsWith("#CHROM")).equals(line))throw new IOException("Changed owned CADD source-candidate bytes");
                    if(!source.equals(previous)){write(writer,source+'\n',written,limits);if(!source.startsWith("#"))count[11]++;previous=source;}else count[12]++;
                }
            }
            budget.verify();if(!before.equals(pin(original,limits.inputBytes(),cancellation)))throw new IOException("Complete original CADD input changed during preparation ledger");
            return new Result(prepared,rows,alleles,new Statistics(count[0],count[1],count[2],count[3],count[4],count[5],count[6],count[7],count[8],count[9],count[10],count[11],count[12],count[13]));
        }catch(IOException|RuntimeException failure){try{writeJson(root.resolve("FAIL2.json"),Map.of("status","FAIL2_NO_COMPLETE_SOURCE_PREPARATION_LEDGER","error",failure.toString(),"required_action","Retain the full original input and partial ledger. Correct the exact format, coordinate, integrity or whole-population capacity cause. Never edit IDs/genotypes, invent alleles or remove records to obtain a passing result."));}catch(IOException diagnostic){failure.addSuppressed(diagnostic);}throw failure;}
    }
    private static InputStream decoded(BufferedInputStream stream)throws IOException {stream.mark(2);int a=stream.read(),b=stream.read();stream.reset();return a==31&&b==139?new GZIPInputStream(stream):stream;}
    private static String next(Reader reader,Limits limits,long[] counters)throws IOException {
        var text=new StringBuilder();int c;while((c=reader.read())!=-1){if(++counters[13]>limits.decodedCharacters())throw new IOException("Complete decoded original CADD input capacity exceeded");if(c=='\n')break;if(text.length()>=limits.lineCharacters())throw new IOException("Complete CADD input line capacity exceeded");text.append((char)c);}
        if(c==-1&&text.isEmpty())return null;while(!text.isEmpty()&&text.charAt(text.length()-1)=='\r')text.setLength(text.length()-1);return text.toString();
    }
    private static String asciiUpper(String value){var result=new StringBuilder(value.length());for(int i=0;i<value.length();i++){char c=value.charAt(i);result.append(c>='a'&&c<='z'?(char)(c-32):c);}return result.toString();}
    private static boolean nucleotides(String value){for(int i=0;i<value.length();i++)if("ACGT".indexOf(value.charAt(i))<0)return false;return true;}
    private static String stripWhitespace(String value){int start=0,end=value.length();while(start<end&&" \t\r\n\f\u000b".indexOf(value.charAt(start))>=0)start++;while(end>start&&" \t\r\n\f\u000b".indexOf(value.charAt(end-1))>=0)end--;return value.substring(start,end);}
    private static String hex(String value){return HexFormat.of().formatHex(value.getBytes(StandardCharsets.ISO_8859_1));}
    private static void jsonLine(Writer writer,Object value,long[] count,Limits limits)throws IOException {write(writer,NextflowJson.json(value)+'\n',count,limits);}
    private static void write(Writer writer,String value,long[] count,Limits limits)throws IOException {if(value.length()>limits.outputBytes()-count[0])throw new IOException("Complete CADD preparation ledger/output capacity exceeded; no truncated ledger");count[0]+=value.length();writer.write(value);}
    private static String key(String source,boolean header)throws IOException {
        String[] f=source.split("\t",-1);if(f.length!=5)throw new IOException("Original source-prepared VCF requires all five fields");
        for(String field:f)if(field.isEmpty()||field.chars().anyMatch(c->" \t\r\n\f\u000b".indexOf(c)>=0))throw new IOException("Whitespace/empty source-prepared sort field is unassessable; no repaired identifier");
        String numeric;
        if(header||f[1].matches("\\+[0-9]+"))numeric="0";else {if(!f[1].matches("[0-9]+"))throw new IOException("Unassessable source-prepared coordinate");int start=0;while(start<f[1].length()-1&&f[1].charAt(start)=='0')start++;numeric=f[1].substring(start);}
        String length=Integer.toString(numeric.length());return hex(f[0])+'\t'+"0000000000".substring(length.length())+length+numeric+'\t'+hex(f[3])+'\t'+hex(f[4])+'\t'+hex(source);
    }
}
