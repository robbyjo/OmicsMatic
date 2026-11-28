/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.io.CleanupMode;
import static org.jlinalg.cli.NextflowFiles.*;

class CaddPredictionLinksTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path temp;
    private static final String INPUT="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tΩ\n1\t0001\tid:a\ta\tt,G\t.\t.\tNaN\tGT\t0|2\n1\t+1\tid:b\tA\tT\nchr1\t2\tliteral\tC\tA\n2\t5\tnonACGT\tN\tA\n2\t6\tequal\tT\tT\n1\t10\tindel\tAC\tAT\n";
    private CaddPredictionInput.Result prepare(String input)throws IOException {
        Path file=temp.resolve("input.vcf");Files.writeString(file,input,StandardCharsets.UTF_8);
        return CaddPredictionInput.prepare(file,temp.resolve("input-ledger"),new CaddPredictionInput.Limits(10000000,10000000,20000000,100000000,100000,100000,10000,1048576,64),()->{});
    }
    private Path reported(String text)throws IOException {Path file=temp.resolve("final.tsv.gz");try(var output=new BlockCompressedOutputStream(file.toFile())){output.write(("## Source test output\n#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n"+text).getBytes(StandardCharsets.ISO_8859_1));}return file;}
    private CaddPredictionLinks.Limits limits(long output){return new CaddPredictionLinks.Limits(20000000,100000000,output,200000000,100000,100000,10000,1048576,64);}
    @Test void everyMultiallelicAndDuplicateInputAliasLinksToEveryLiteralReportedAnnotation()throws Exception {
        var prepared=prepare(INPUT);Path finalFile=reported("1\t1\tA\tT\t0.123\t5\n1\t1\tA\tT\t0.234\t6\n1\t1\tA\tG\t-0.1\t1\n1\t11\tC\tT\t0.3\t7\n");Pin original=pin(temp.resolve("input.vcf"),10000000,()->{}),before=pin(finalFile,1000000,()->{});
        var result=CaddPredictionLinks.run(prepared.alleleLedger(),finalFile,temp.resolve("links"),limits(20000000),()->{});var s=result.summary();
        assertEquals(7L,s.get("original_alternate_alleles"));assertEquals(5L,s.get("preparation_eligible_alleles"));assertEquals(2L,s.get("source_omitted_during_preparation"));assertEquals(1L,s.get("eligible_without_original_reported_result"));assertEquals(4L,s.get("alleles_with_original_reported_results"));assertEquals(6L,s.get("result_links"));assertEquals(3L,s.get("unassessable_alleles"));
        assertEquals("physical_line\tdata_row\tallele_index\toriginal_reported_row\n2\t1\t1\t1\n2\t1\t1\t2\n2\t1\t2\t3\n3\t2\t1\t1\n3\t2\t1\t2\n7\t6\t1\t4\n",Files.readString(result.links()));
        var rows=Files.readAllLines(result.statuses());assertEquals(7,rows.size());var first=object(SimpleJson.parse(rows.get(0)));assertEquals("69643a61",first.get("original_id_hex"));assertEquals("0001",new String(HexFormat.of().parseHex(strings(first.get("prepared_fields_hex")).get(1)),StandardCharsets.US_ASCII));assertEquals("1",first.get("source_reported_position"));assertEquals(true,first.get("source_position_token_canonicalized"));
        var unknown=object(SimpleJson.parse(rows.get(3)));assertEquals("UNASSESSABLE_NO_ORIGINAL_REPORTED_RESULT",unknown.get("result_state"));assertEquals("63687231",strings(unknown.get("prepared_fields_hex")).get(0));assertEquals(false,s.get("contig_allele_and_identifier_alias_inference"));assertEquals(false,s.get("zero_negative_or_other_biological_inference_for_omissions"));
        assertEquals(original,pin(temp.resolve("input.vcf"),10000000,()->{}));assertEquals(before,pin(finalFile,1000000,()->{}));
    }
    @Test void sourceCannotIntroduceAnUnlinkedOrRenamedContigResult()throws Exception {
        var prepared=prepare("chr1\t2\tid\tC\tA\n");Path finalFile=reported("1\t2\tC\tA\t0.1\t1\n");
        var failure=assertThrows(IOException.class,()->CaddPredictionLinks.run(prepared.alleleLedger(),finalFile,temp.resolve("links"),limits(20000000),()->{}));assertTrue(failure.getMessage().contains("without a literal prepared original-allele link"));assertTrue(Files.isRegularFile(temp.resolve("links/FAIL2.json")));assertFalse(Files.exists(temp.resolve("links/COMPLETED.json")));
    }
    @Test void noncanonicalReportedCoordinatesAreRetainedAndRefusedRatherThanRepaired()throws Exception {
        var prepared=prepare("1\t1\tid\tC\tA\n");Path finalFile=reported("1\t0001\tC\tA\t0.1\t1\n");Pin before=pin(finalFile,1000000,()->{});
        var failure=assertThrows(IOException.class,()->CaddPredictionLinks.run(prepared.alleleLedger(),finalFile,temp.resolve("links"),limits(20000000),()->{}));assertTrue(failure.getMessage().contains("noncanonical"));assertEquals(before,pin(finalFile,1000000,()->{}));
    }
    @Test void noReportedResultIsExplicitlyUnassessableForEveryInputAllele()throws Exception {
        var prepared=prepare("1\t1\tid\tC\tA\n1\t2\tn\tN\tG\n");var result=CaddPredictionLinks.run(prepared.alleleLedger(),reported(""),temp.resolve("links"),limits(20000000),()->{});
        assertEquals(2L,result.summary().get("unassessable_alleles"));assertEquals(0L,result.summary().get("result_links"));assertEquals(2,Files.readAllLines(result.statuses()).size());assertEquals(1,Files.readAllLines(result.links()).size());
    }
    @Test void diskSortPreservesAllAliasesAcrossMultipleRuns()throws Exception {
        var text=new StringBuilder();for(int i=0;i<1500;i++)text.append("1\t1\topaque:").append(i).append("\tC\tA\t.\t.\t.\tGT\t0/1\n");
        var prepared=prepare(text.toString());var result=CaddPredictionLinks.run(prepared.alleleLedger(),reported("1\t1\tC\tA\t0.1\t1\n1\t1\tC\tA\t0.2\t2\n"),temp.resolve("links"),limits(20000000),()->{});
        assertEquals(3000L,result.summary().get("result_links"));assertEquals(1500,Files.readAllLines(result.statuses()).size());assertEquals(3001,Files.readAllLines(result.links()).size());assertEquals(0L,result.summary().get("unassessable_alleles"));
    }
    @Test void outputCapacityFailureAdmitsNoPartialMapping()throws Exception {
        var prepared=prepare("1\t1\tid\tC\tA\n");var failure=assertThrows(IOException.class,()->CaddPredictionLinks.run(prepared.alleleLedger(),reported("1\t1\tC\tA\t0.1\t1\n"),temp.resolve("links"),limits(1),()->{}));assertTrue(failure.getMessage().contains("capacity"));assertFalse(Files.exists(temp.resolve("links/COMPLETED.json")));
    }
}
