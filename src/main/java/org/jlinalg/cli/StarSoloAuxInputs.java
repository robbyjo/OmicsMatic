/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.StarSoloIo.*;

/** Literal complete auxiliary ledgers; no sample, variant or junction subset is generated. */
final class StarSoloAuxInputs {
    private StarSoloAuxInputs() { }
    static Map<String,Object> lines(Path file,Path ledger,StarSoloRequest.Capacity limits,Budget budget,Runnable cancellation)throws IOException {
        long count=0;try(var input=new Lines(file,limits.lineBytes(),limits.fileBytes(),cancellation);var output=budget.output(ledger)){
            for(byte[] raw=input.next();raw!=null;raw=input.next())jsonLine(output,Map.of("line",++count,"original_hex",hex(raw)));
        }return Map.of("complete_lines",count,"file",pinMap(NextflowFiles.pin(file,limits.fileBytes(),cancellation)),"original_rows_removed_or_rewritten",false);
    }
    static Map<String,Object> vcf(Path file,String firstSample,Path ledger,StarSoloRequest.Capacity limits,Budget budget,Runnable cancellation)throws IOException {
        long count=0,variants=0;int columns=0;boolean format=false;List<String> samples=List.of();
        try(var input=new Lines(file,limits.lineBytes(),limits.fileBytes(),cancellation);var output=budget.output(ledger)){
            for(byte[] raw=input.next();raw!=null;raw=input.next()){
                String text=utf8Strict(raw);var row=new LinkedHashMap<String,Object>();row.put("line",++count);row.put("original_hex",hex(raw));
                if(count==1){if(!text.matches("##fileformat=VCFv4\\.[0-9]+"))throw new IOException("Declare a complete original VCF4 file with its fileformat header; no VCF header inferred");format=true;}
                if(text.startsWith("##")){if(columns!=0)throw new IOException("Original VCF metadata occurs after its column header");row.put("kind","original-metadata");}
                else if(text.startsWith("#")){
                    var fields=List.of(text.split("\\t",-1));if(columns!=0||fields.size()<10||!fields.subList(0,9).equals(List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT")))throw new IOException("Original VCF column header cannot represent the source first-sample genotype workflow");
                    samples=fields.subList(9,fields.size());if(!samples.get(0).equals(firstSample))throw new IOException("Requested original WASP sample is not VCF column 10. STAR2.7.11b has no sample-selection option; preserve the complete original VCF and choose a compatible explicit analysis, without column reordering or subsetting to pass.");
                    if(samples.size()>limits.axisEntries()||new HashSet<>(samples).size()!=samples.size()||samples.stream().anyMatch(String::isEmpty))throw new IOException("Invalid/excessive duplicate original VCF sample headers");
                    columns=fields.size();row.put("kind","original-column-header");row.put("original_samples",samples);
                }else {
                    String[] fields=text.split("\\t",-1);if(columns==0||fields.length!=columns||fields[0].isEmpty()||!fields[1].matches("[1-9][0-9]*")||fields[3].isEmpty()||fields[4].isEmpty())throw new IOException("Invalid complete original VCF data row/field population; no line skipped or repaired");
                    try{Long.parseLong(fields[1]);}catch(NumberFormatException invalid){throw new IOException("Original VCF position exceeds native coordinate capacity",invalid);}
                    for(String field:fields)if(field.chars().anyMatch(c->Character.isWhitespace(c)||Character.isISOControl(c)))throw new IOException("Whitespace/control inside original VCF tab field cannot be represented by upstream stream parsing");
                    if(!fields[8].split(":",-1)[0].equals("GT"))throw new IOException("Original STAR2.7.11b assumes genotype first in VCF column 10; FORMAT must start with GT. Original columns are not reordered or rewritten.");
                    row.put("kind","original-variant");row.put("variant",++variants);row.put("original_fields",List.of(fields));row.put("source_sample_column",10);row.put("source_first_sample",firstSample);
                }
                jsonLine(output,row);
            }
        }
        if(!format||columns==0)throw new IOException("Missing complete original VCF metadata/header");
        return Map.of("complete_lines",count,"original_variant_rows",variants,"source_first_sample",firstSample,"original_sample_headers",samples,"source_sample_column",10,"file",pinMap(NextflowFiles.pin(file,limits.fileBytes(),cancellation)),"original_variants_or_samples_removed_or_rewritten",false);
    }
}
