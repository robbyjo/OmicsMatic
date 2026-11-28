/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.junit.jupiter.api.Assertions.*;

class CaddPredictionInputTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path directory;int serial;
    static CaddPredictionInput.Limits limits(){return new CaddPredictionInput.Limits(20000000,20000000,40000000,128000000,100000,100000,100000,1048576,1024);}
    Path input(String data)throws IOException{return Files.writeString(directory.resolve("input-"+(serial++)+".vcf"),data,StandardCharsets.ISO_8859_1);}
    CaddPredictionInput.Result prepare(Path file,CaddPredictionInput.Limits cap)throws IOException{return CaddPredictionInput.prepare(file,directory.resolve("scratch-"+(serial++)),cap,()->{});}
    String text(Path path)throws IOException{return Files.readString(path,StandardCharsets.ISO_8859_1);}
    @Test void entireHeaderlessOriginalStyleInputIsSortedAndPrepared()throws Exception {
        Path file=input("1\t10008\tid\tA\tG\n1\t10001\t.\tT\tA\n1\t10008\t.\tA\tAA\n");byte[] original=Files.readAllBytes(file);var result=prepare(file,limits());
        assertEquals("1\t10001\t.\tT\tA\n1\t10008\t.\tA\tAA\n1\t10008\t.\tA\tG\n",text(result.prepared()));assertEquals(3,result.statistics().dataRows());assertEquals(3,result.statistics().preparedUniqueRows());assertArrayEquals(original,Files.readAllBytes(file));
    }
    @Test void retainsOpaqueIdsAllGenotypesAndExplicitOmittedDuplicateAlleles()throws Exception {
        String header="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n";
        Path file=input("##fileformat=VCFv4.2\n"+header+"chr1\t0002\tÿ\tac\tac,at,N,<DEL>,AT\t.\tPASS\tx=NaN\tGT:X:Y\t1|0:NaN:Inf\n");
        var result=prepare(file,limits());assertEquals("#CHROM\tPOS\tID\tREF\tALT\nchr1\t3\t.\tC\tT\n",text(result.prepared()));var stats=result.statistics();
        assertEquals(5,stats.alternateAlleles());assertEquals(2,stats.eligibleAlleles());assertEquals(3,stats.sourceOmittedAlleles());assertEquals(1,stats.collapsedDuplicateRows());assertEquals(1,stats.rowsWithGenotypeColumns());
        assertTrue(text(result.originalRows()).contains("317c303a4e614e3a496e66"));assertTrue(text(result.alleleLedger()).contains("\"original_id_hex\":\"ff\""));assertTrue(text(result.alleleLedger()).contains("SOURCE_OMITS_REF_EQUALS_ALT"));assertTrue(text(result.alleleLedger()).contains("SOURCE_OMITS_NON_ACGT"));
    }
    @Test void originalCoordinateSpellingSurvivesUnlessSourcePrefixTrimmingChangesIt()throws Exception {
        var result=prepare(input("1\t0002\tid\tA\tC\r\n1\t0002\tid\tAA\tAG"),limits());String resultText=text(result.prepared());assertTrue(resultText.contains("1\t0002\t.\tA\tC\n"));assertTrue(resultText.contains("1\t3\t.\tA\tG\n"));assertEquals(2,result.statistics().preparedUniqueRows());
    }
    @Test void malformedRowsAndSourceUnsupportedAllelesAreCountedExplicitly()throws Exception {
        var result=prepare(input("##meta\n\n1\t2\n1\t3\tid\tA\tN\n"),limits());assertEquals("",text(result.prepared()));assertEquals(4,result.statistics().physicalLines());assertEquals(3,result.statistics().dataRows());assertEquals(2,result.statistics().malformedSourceOmittedRows());assertEquals(1,result.statistics().sourceOmittedAlleles());assertTrue(text(result.originalRows()).contains("SOURCE_OMITS_MALFORMED_ROW"));
    }
    @Test void emptyAlleleAndInvalidEligibleCoordinatesAdmitNoCompleteLedger()throws Exception {
        for(String row:List.of("1\t2\tid\t\tC\n","1\tNaN\tid\tA\tC\n","1\t0\tid\tA\tG\n"))assertThrows(IOException.class,()->prepare(input(row),limits()));
    }
    @Test void gzipCrLfAndUnterminatedLastLineRetainSourceSemantics()throws Exception {
        Path compressed=directory.resolve("source.vcf.gz");try(var out=new GZIPOutputStream(Files.newOutputStream(compressed))){out.write("1\t2\tid\ta\tc\r\n1\t3\tid2\tg\tt".getBytes(StandardCharsets.US_ASCII));}
        var result=prepare(compressed,limits());assertEquals("1\t2\t.\tA\tC\n1\t3\t.\tG\tT\n",text(result.prepared()));assertEquals(2,result.statistics().physicalLines());assertTrue(text(result.alleleLedger()).contains("\"original_alt_hex\":\"63\""));
    }
    @Test void wholeSourceAlleleOutputAndWorkspaceCapsNeverReturnSubset()throws Exception {
        Path file=input("1\t2\tid\tA\tC,G\n1\t3\tid\tG\tA\n");var standard=limits();
        for(var cap:List.of(new CaddPredictionInput.Limits(1,20000000,40000000,128000000,100000,100000,100000,1048576,1024),new CaddPredictionInput.Limits(20000000,1,40000000,128000000,100000,100000,100000,1048576,1024),new CaddPredictionInput.Limits(20000000,20000000,1,128000000,100000,100000,100000,1048576,1024),new CaddPredictionInput.Limits(20000000,20000000,40000000,1,100000,100000,100000,1048576,1024),new CaddPredictionInput.Limits(20000000,20000000,40000000,128000000,1,100000,100000,1048576,1024),new CaddPredictionInput.Limits(20000000,20000000,40000000,128000000,100000,1,100000,1048576,1024)))assertThrows(IOException.class,()->prepare(file,cap));
        assertEquals(3,prepare(file,standard).statistics().eligibleAlleles());
    }
    @Test void multiRunSortingKeepsEveryRowAndOnlyCollapsesExactPreparedDuplicates()throws Exception {
        var data=new StringBuilder();String ref="A".repeat(120),alt="C".repeat(120);for(int i=1500;i>0;i--)data.append("1\t").append(i).append("\tid-š\t").append(ref).append('\t').append(alt).append('\n');
        Path source=Files.writeString(directory.resolve("utf8-multirun.vcf"),data.toString(),StandardCharsets.UTF_8);byte[] before=Files.readAllBytes(source);
        var result=prepare(source,limits());assertEquals(1500,result.statistics().eligibleAlleles());assertEquals(1500,result.statistics().preparedUniqueRows());assertTrue(text(result.prepared()).startsWith("1\t1\t.\t"));assertTrue(Files.exists(result.prepared().getParent().resolve("sort/sorted.tsv")));assertArrayEquals(before,Files.readAllBytes(source));assertTrue(text(result.originalRows()).contains("69642dc5a1"));
    }
}
