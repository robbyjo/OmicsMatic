/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.contact.HicProContactAudit;

/** Every original selected row and duplicate coordinate key, without replacing GNU version-sort. */
final class HicProDedupAudit {
    private HicProDedupAudit(){ }
    static long keys(List<Path> inputs,Path keys,Path rows,HicProRequest.Capacity c,Runnable cancellation)throws IOException{
        long n=0,bytes=0;try(var output=Files.newBufferedWriter(keys,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);var full=Files.newBufferedWriter(rows,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)){
            for(Path input:inputs)try(var lines=new HicProIo.Lines(input,c,false,cancellation)){
                String row;while((row=lines.next())!=null){if(++n>c.reads())throw new IOException("Complete valid contact population exceeds capacity");var p=HicProContactAudit.project(row);String key=String.join("\t",p.firstChromosome(),Long.toString(p.firstPosition()),p.secondChromosome(),Long.toString(p.secondPosition()));output.write(key);output.write('\n');full.write(row);full.write('\n');bytes=Math.addExact(bytes,(row+'\n').getBytes(StandardCharsets.UTF_8).length);if(bytes>c.fileBytes())throw new IOException("Complete valid contact concatenation exceeds file capacity");}
            }
        }return n;
    }
    static Map<String,Object> run(List<Path> valid,Path allValid,boolean remove,Path scratch,HicProRequest.Capacity c,Runnable cancellation)throws IOException{
        Files.createDirectory(scratch);Path full=scratch.resolve("all-classified-valid-rows.tsv"),selected=scratch.resolve("all-selected-valid-rows.tsv"),allKeys=scratch.resolve("all-coordinate-keys.tsv"),selectedKeys=scratch.resolve("selected-coordinate-keys.tsv");
        long before=keys(valid,allKeys,full,c,cancellation),after=keys(List.of(allValid),selectedKeys,selected,c,cancellation);
        if(remove){
            HicProRows.subset(full,selected,scratch.resolve("selected-row-membership"),c,cancellation);
            Path uniqueAll=scratch.resolve("unique-full-keys.tsv"),uniqueSelected=scratch.resolve("unique-selected-keys.tsv");long unique=HicProRows.distinct(allKeys,uniqueAll,scratch.resolve("full-key-runs"),c,cancellation),uniqueAfter=HicProRows.distinct(selectedKeys,uniqueSelected,scratch.resolve("selected-key-runs"),c,cancellation);
            if(unique!=after||uniqueAfter!=after)throw new IOException("Original duplicate removal did not retain exactly one complete member of each coordinate key");HicProRows.compare(uniqueAll,uniqueSelected,scratch.resolve("complete-key-population"),c,cancellation);
        }else HicProRows.compare(full,selected,scratch.resolve("no-duplicates-removed"),c,cancellation);
        return Map.of("complete_classified_valid_rows",before,"complete_selected_rows",after,"removed_rows",before-after,"every_selected_row_and_multiplicity_verified",true,"coordinate_key_ignores_strand_as_source",true,"exact_GNU_version_sort_order_independently_recomputed",false,"representative_is_original_member",true);
    }
}
