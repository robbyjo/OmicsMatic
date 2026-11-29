/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.junit.jupiter.api.Assertions.*;

/** Manually enumerated four-base representation controls; genuine source profiles are separate retained checks. */
class BwaMem2SamAuditTest {
    @TempDir(cleanup=CleanupMode.NEVER)Path root;
    final String header="@SQ\tSN:one\tLN:4\n@RG\tID:g\tSM:s\tPL:ILLUMINA\n@PG\tID:bwa-mem2\tPN:bwa-mem2\tVN:2.2.1\n";
    final String record="r\t0\tone\t1\t60\t4M\t*\t0\t0\tACGA\tJKLM\tNM:i:0\tMD:Z:4\tRG:Z:g\n";
    BwaMem2Reference.Result fixture()throws Exception {
        Files.writeString(root.resolve("ref.fa"),">one\nACGA\n");Files.writeString(root.resolve("ref.ann"),"4 1 11\n0 one (null)\n0 4 0\n");Files.writeString(root.resolve("ref.amb"),"4 1 0\n");Files.write(root.resolve("ref.pac"),new byte[]{0x18,0,0});Files.write(root.resolve("ref.0123"),new byte[]{0,1,2,0,3,1,2,3});Files.writeString(root.resolve("reads.fq"),"@r/9 original\nacga\n+\nJKLM\n");
        return BwaMem2Reference.audit(root.resolve("ref.fa"),root.resolve("ref"),new BwaMem2Reference.Limits(100000,100000,1000,1000,100,100),()->{});
    }
    java.util.Map<String,Object> audit(BwaMem2Reference.Result reference)throws Exception{return BwaMem2SamAudit.audit(root.resolve("source.sam"),root.resolve("reads.fq"),null,root.resolve("ref"),reference,new BwaMem2Fastq.Limits(100000,100000,10000,10000,1000,100000),new BwaMem2SamAudit.Limits(100000,100000,10000,1000),new BwaMem2SamAudit.Settings("g","s",null,false),()->{});}
    @Test void originalReadNameCaseQualityAndEveryCigarBaseAgreeWithIndex()throws Exception {var ref=fixture();Files.writeString(root.resolve("source.sam"),header+record);var result=audit(ref);assertEquals(1L,result.get("mapped_primary_records"));assertEquals(1L,result.get("original_source_name_suffix_projections"));assertEquals(Boolean.FALSE,result.get("biological_alignment_optimality_or_unique_mapping_proved"));}
    @Test void mismatchedNmMdQualityDictionaryAndMateFlagsAreRefused()throws Exception {
        var ref=fixture();for(String sam:java.util.List.of(header+record.replace("NM:i:0","NM:i:1"),header+record.replace("MD:Z:4","MD:Z:3A0"),header+record.replace("JKLM","JLKM"),header.replace("LN:4","LN:5")+record,header+record.replace("r\t0\t","r\t2\t"))){Files.writeString(root.resolve("source.sam"),sam);assertThrows(IOException.class,()->audit(ref));}
    }
    @Test void secondaryMissingSequenceRemainsUnreportedWhileOriginalQueryChecksContinue()throws Exception {var ref=fixture();String secondary=record.replace("r\t0\t","r\t256\t").replace("\tACGA\tJKLM\t","\t*\t*\t");Files.writeString(root.resolve("source.sam"),header+record+secondary);var result=audit(ref);assertEquals(1L,result.get("source_secondary_sequence_fields_unreported"));assertEquals(1L,result.get("primary_records"));}
}
