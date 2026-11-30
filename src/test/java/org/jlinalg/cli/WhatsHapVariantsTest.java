/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class WhatsHapVariantsTest {
    @TempDir Path temporary;
    private int number;
    private static WhatsHapVariants.Limits limits(long rows,long calls){return new WhatsHapVariants.Limits(1000000,2000000,rows,calls,10,10000,100,100000,20,20,100);}
    private Path vcf(String samples,String...rows)throws IOException {
        Path path=temporary.resolve("vcf-"+(number++)+".vcf");
        Files.writeString(path,"##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+samples+"\n"+String.join("\n",rows)+"\n");return path;
    }
    private static String row(int pos,String format,String...calls){return"chr1\t"+pos+"\t.\tA\tC\t500.0\t.\t.\t"+format+"\t"+String.join("\t",calls);}
    private WhatsHapVariants.Inspection inspect(Path file)throws IOException{return WhatsHapVariants.inspect(file,limits(1000,10000),()->{});}
    @Test void countsMissingHaploidAndUnassessedPhaseWithoutInventingPloidy()throws Exception {
        var result=inspect(vcf("S",row(1,"GT","0|1"),row(2,"GT:PS","1|0:0"),row(3,"GT","0/1"),row(4,"GT","1/1"),row(5,"GT","."),row(6,"GT","0/."),row(7,"GT","1")));
        assertEquals(7,result.variants());assertEquals(7,result.genotypeCalls());assertEquals(2,result.phasedHeterozygotes());assertEquals(1,result.unphasedHeterozygotes());assertEquals(1,result.homozygotes());assertEquals(1,result.haploidCalls());assertEquals(2,result.missingCalls());assertEquals(1,result.partiallyMissingCalls());assertEquals(1,result.phasedHeterozygotesWithoutPS());
    }
    @Test void completeTrustedPhaseAllowsOrientationChangesButKeepsDuplicateSites()throws Exception {
        Path before=vcf("literal sample",row(1,"GT","0/1"),row(1,"GT","1/0"),row(2,"GT","1/1"));
        Path after=vcf("literal sample",row(1,"GT:PS","1|0:1"),row(1,"GT:PS","0|1:1"),row(2,"GT:PS","1/1:."));
        var result=WhatsHapVariants.compareTrustedPhase(before,after,limits(3,3),()->{});assertEquals(3,result.output().variants());assertEquals(2,result.output().phasedHeterozygotes());assertEquals(result.input().orderedVariantSha256(),result.output().orderedVariantSha256());assertNotEquals(result.input().rawGenotypePhaseSha256(),result.output().rawGenotypePhaseSha256());assertEquals(0,result.nonPhasingSerializationDifferenceRows());
    }
    @Test void sourceNumericSerializationDifferencesAreExposedWithoutRepairOrTolerance()throws Exception {
        Path before=vcf("S",row(1,"GT:DP","0/1:001"));Path after=vcf("S",row(1,"GT:PS:DP","0|1:1:1").replace("500.0","500"));
        assertEquals(1,WhatsHapVariants.compareTrustedPhase(before,after,limits(1,1),()->{}).nonPhasingSerializationDifferenceRows());assertTrue(Files.readString(before).contains("001"));
    }
    @Test void lateChangedAlleleOrMissingnessNeverReturnsACompletePrefix()throws Exception {
        Path before=vcf("S",row(1,"GT","0/1"),row(2,"GT","0/."));
        for(String changed:List.of("0/0","./.","0")){Path after=vcf("S",row(1,"GT:PS","0|1:1"),row(2,"GT",changed));assertThrows(IOException.class,()->WhatsHapVariants.compareTrustedPhase(before,after,limits(2,2),()->{}));}
    }
    @Test void exactSampleAndVariantOrderCannotBeRelabelled()throws Exception {
        Path before=vcf("S1\tS2",row(1,"GT","0/1","1/1"));Path reordered=vcf("S2\tS1",row(1,"GT","1/1","0/1"));assertThrows(IOException.class,()->WhatsHapVariants.compareTrustedPhase(before,reordered,limits(1,2),()->{}));
        Path changed=vcf("S1\tS2",row(2,"GT","0/1","1/1"));assertThrows(IOException.class,()->WhatsHapVariants.compareTrustedPhase(before,changed,limits(1,2),()->{}));
    }
    @Test void wholeRowAndGenotypeCapacitiesRejectLateExcess()throws Exception {
        Path file=vcf("S1\tS2",row(1,"GT","0/1","1/1"),row(2,"GT","1/1","0/1"));
        assertThrows(IOException.class,()->WhatsHapVariants.inspect(file,limits(1,4),()->{}));assertThrows(IOException.class,()->WhatsHapVariants.inspect(file,limits(2,3),()->{}));assertEquals(4,inspect(file).genotypeCalls());
    }
    @Test void missingExtraOrReorderedRowsCannotBecomeACompleteResult()throws Exception {
        Path before=vcf("S",row(1,"GT","0/1"),row(2,"GT","0/1"));
        for(Path after:List.of(vcf("S",row(1,"GT","0|1")),vcf("S",row(1,"GT","0|1"),row(2,"GT","0|1"),row(3,"GT","0|1")),vcf("S",row(2,"GT","0|1"),row(1,"GT","0|1"))))assertThrows(IOException.class,()->WhatsHapVariants.compareTrustedPhase(before,after,limits(10,10),()->{}));
    }
    @Test void completeConcatenatedGzipAndCrcEofAreChecked()throws Exception {
        Path original=vcf("S",row(1,"GT","0/1"),row(2,"GT","1/1"));byte[] text=Files.readAllBytes(original);int split=new String(text,StandardCharsets.UTF_8).indexOf("chr1\t2");
        var bytes=new ByteArrayOutputStream();for(byte[] piece:List.of(Arrays.copyOfRange(text,0,split),Arrays.copyOfRange(text,split,text.length))){try(var gzip=new GZIPOutputStream(bytes)){gzip.write(piece);}}
        byte[] complete=bytes.toByteArray();Path file=temporary.resolve("complete.gz");Files.write(file,complete);assertEquals(2,inspect(file).variants());assertTrue(inspect(file).compressed());
        byte[] bad=complete.clone();bad[bad.length-8]^=1;Files.write(file,bad);assertThrows(IOException.class,()->inspect(file));Files.write(file,Arrays.copyOf(complete,complete.length-1));assertThrows(IOException.class,()->inspect(file));
        Files.write(file,complete);Files.write(file,new byte[]{1},StandardOpenOption.APPEND);assertThrows(IOException.class,()->inspect(file));
    }
    @Test void malformedUtf8AndLateFormatOrGtErrorsAreRefused()throws Exception {
        for(String value:List.of("0/2","0//1","0|1/1","-1/0","0/","0/1:bad")){Path file=vcf("S",row(1,"GT","0/1"),row(2,"GT",value));assertThrows(IOException.class,()->inspect(file),value);}
        Path file=vcf("S",row(1,"GT","0/1"));Files.write(file,new byte[]{(byte)0xc3},StandardOpenOption.APPEND);assertThrows(IOException.class,()->inspect(file));
    }
    @Test void alternateAlleleOrderingAndSymbolicSitesStayLiteral()throws Exception {
        Path before=vcf("S",row(1,"GT","1/2").replace("\tC\t","\tC,G\t"));Path after=vcf("S",row(1,"GT:PS","2|1:1").replace("\tC\t","\tC,G\t"));assertEquals(1,WhatsHapVariants.compareTrustedPhase(before,after,limits(1,1),()->{}).output().phasedHeterozygotes());
        Path reordered=vcf("S",row(1,"GT:PS","1|2:1").replace("\tC\t","\tG,C\t"));assertThrows(IOException.class,()->WhatsHapVariants.compareTrustedPhase(before,reordered,limits(1,1),()->{}));assertEquals(1,inspect(vcf("S",row(1,"GT","0/1").replace("\tC\t","\t<DEL>\t"))).variants());
    }
    @Test void decodedBytesAndRecordCharactersHaveExplicitWholeFileBounds()throws Exception {
        Path file=vcf("S",row(1,"GT","0/1"));var small=new WhatsHapVariants.Limits(1000000,10,10,10,1,10000,100,100000,20,20,10);assertThrows(IOException.class,()->WhatsHapVariants.inspect(file,small,()->{}));
        Path longLine=vcf("S",row(1,"GT","0/1").replace("\t.\t.\tGT", "\t.\t"+"X".repeat(1000)+"\tGT"));var lineLimit=new WhatsHapVariants.Limits(1000000,2000000,10,10,1,100,100,100000,20,20,10);assertThrows(IOException.class,()->WhatsHapVariants.inspect(longLine,lineLimit,()->{}));
    }
    @Test void zeroVariantSourceOutcomeRemainsAnExplicitEmptyPopulation()throws Exception {
        Path file=vcf("S");String content=Files.readString(file);Files.writeString(file,content.substring(0,content.length()-1));assertEquals(0,inspect(file).variants());assertEquals(0,inspect(file).phasedHeterozygotes());
    }
}
