/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;
import htsjdk.samtools.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.sequence.BismarkCytosines.*;

class BismarkCytosinesTest {
    @TempDir Path temp;
    record Reference(Path fasta,SAMSequenceDictionary dictionary) { }
    Reference reference(String... pairs)throws IOException {
        Path file=temp.resolve("reference-"+UUID.randomUUID()+".fa");var fasta=new StringBuilder();var index=new StringBuilder();var dictionary=new SAMSequenceDictionary();
        for(int i=0;i<pairs.length;i+=2) {
            String name=pairs[i],sequence=pairs[i+1];fasta.append('>').append(name).append('\n');long offset=fasta.toString().getBytes(StandardCharsets.UTF_8).length;
            index.append(name).append('\t').append(sequence.length()).append('\t').append(offset).append('\t').append(sequence.length()).append('\t').append(sequence.length()+1).append('\n');
            fasta.append(sequence).append('\n');dictionary.addSequence(new SAMSequenceRecord(name,sequence.length()));
        }
        Files.writeString(file,fasta);Files.writeString(Path.of(file+".fai"),index);return new Reference(file,dictionary);
    }
    Reference originalContexts()throws IOException {return reference("chrB","GACTC","chrA","acgta","chrN","NCNG");}
    Path file(String data,boolean gzip)throws IOException {
        Path p=temp.resolve(UUID.randomUUID()+(gzip?".txt.gz":".txt"));
        if(gzip)try(var out=new GZIPOutputStream(Files.newOutputStream(p))){out.write(data.getBytes(StandardCharsets.UTF_8));}
        else Files.writeString(p,data);return p;
    }
    Summary coverage(String data,Coordinates c,Contexts mode,long cap)throws IOException {
        var r=originalContexts();return inspectCoverage(file(data,false),r.fasta,r.dictionary,c,mode,cap,1_000_000,1000,()->{});
    }
    String whole(){return "chrA\t2\t+\t1\t2\tCG\tCGT\nchrA\t3\t-\t0\t0\tCG\tCGT\nchrN\t2\t+\t2\t1\tCHG\tCNG\nchrN\t4\t-\t0\t0\tCHG\tCNG\nchrB\t3\t+\t0\t4\tCHH\tCTC\n";}
    Summary genome(String text,Contexts mode,long cap)throws IOException {var r=originalContexts();return inspectGenomeWide(file(text,false),r.fasta,r.dictionary,Coordinates.ONE_BASED,mode,cap,1_000_000,1000,()->{});}

    @Test void completeGenomeRetainsZerosOriginalWildcardsAndArbitraryContigOrder()throws IOException {
        var s=genome(whole(),Contexts.ALL_CX,5);assertEquals(5,s.records());assertEquals(3,s.methylated());assertEquals(7,s.unmethylated());assertEquals(2,s.zeroCoverageSites());
        assertEquals(Map.of("CG",2L,"CHG",2L,"CHH",1L),s.contexts());assertEquals(64,s.canonicalRecordsSha256().length());
        assertThrows(UnsupportedOperationException.class,()->s.contexts().put("invented",1L));
    }
    @Test void cgOnlyPopulationIsExplicitAndDoesNotRequireNonCgContigs()throws IOException {
        String cg="chrA\t2\t+\t0\t0\tCG\tCGT\nchrA\t3\t-\t0\t0\tCG\tCGT\n";assertEquals(2,genome(cg,Contexts.CG_ONLY,2).zeroCoverageSites());
        assertThrows(IOException.class,()->genome(cg,Contexts.ALL_CX,10));assertThrows(IOException.class,()->genome(whole(),Contexts.CG_ONLY,10));
    }
    @Test void genomeWidePrefixesMissingContigsAndMissingUncoveredRowsAreRefused() {
        for(String text:new String[]{whole().substring(0,whole().lastIndexOf("chrB")),whole().replace("chrA\t3\t-\t0\t0\tCG\tCGT\n",""),""})
            assertThrows(IOException.class,()->genome(text,Contexts.ALL_CX,100));
        assertThrows(IOException.class,()->genome(whole(),Contexts.ALL_CX,4));
    }
    @Test void referenceStrandTripletContextAndDuplicatesAreNotRepaired() {
        for(String text:new String[]{whole().replace("chrA\t2\t+","chrA\t2\t-"),whole().replaceFirst("CGT","CGA"),whole().replaceFirst("CG\\tCGT","CHH\tCGT"),whole().replace("chrA\t3","chrA\t2"),whole()+whole()})
            assertThrows(IOException.class,()->genome(text,Contexts.ALL_CX,100));
    }
    @Test void originalCoveragePercentagesFollowIntegerCountsAndNeverRewriteTokens()throws IOException {
        String text="chrN\t2\t2\t33.3333333333333\t1\t2\nchrA\t2\t2\t100\t1\t0\n";var s=coverage(text,Coordinates.ONE_BASED,Contexts.ALL_CX,2);assertEquals(2,s.records());assertEquals(2,s.methylated());assertEquals(2,s.unmethylated());
        assertThrows(IOException.class,()->coverage(text.replace("33.3333333333333","33.333333334"),Coordinates.ONE_BASED,Contexts.ALL_CX,2));
        assertNotEquals(s.canonicalRecordsSha256(),coverage(text.replace("100","1e2"),Coordinates.ONE_BASED,Contexts.ALL_CX,2).canonicalRecordsSha256());
    }
    @Test void coverageCoordinateConventionsMustBeDeclared()throws IOException {
        assertEquals(1,coverage("chrA\t1\t2\t0\t0\t2\n",Coordinates.ZERO_BASED,Contexts.CG_ONLY,1).records());
        assertThrows(IOException.class,()->coverage("chrA\t1\t2\t0\t0\t2\n",Coordinates.ONE_BASED,Contexts.CG_ONLY,1));
        assertThrows(IOException.class,()->coverage("chrA\t2\t2\t0\t0\t2\n",Coordinates.ZERO_BASED,Contexts.CG_ONLY,1));
        assertThrows(IOException.class,()->coverage("chrA\t0\t0\t0\t0\t2\n",Coordinates.ONE_BASED,Contexts.CG_ONLY,1));
    }
    @Test void boundaryCoverageStaysPresentWithContextUnassessed()throws IOException {
        var s=coverage("chrB\t1\t1\t100\t1\t0\nchrB\t5\t5\t0\t0\t2\n",Coordinates.ONE_BASED,Contexts.CG_ONLY,2);
        assertEquals(2,s.records());assertEquals(2,s.boundaryRowsWithoutThreeBaseContext());assertTrue(s.contexts().isEmpty());
    }
    @Test void invalidNonfiniteCountsPercentagesAndHugeExponentsAreRefused() {
        for(String p:new String[]{"NaN","Infinity","-1","101","33.333","1e-2000000000"})assertThrows(IOException.class,()->coverage("chrA\t2\t2\t"+p+"\t1\t2\n",Coordinates.ONE_BASED,Contexts.CG_ONLY,10));
        for(String counts:new String[]{"-1\t2","1.1\t2","0\t0",Long.MAX_VALUE+"\t1"})assertThrows(IOException.class,()->coverage("chrA\t2\t2\t0\t"+counts+"\n",Coordinates.ONE_BASED,Contexts.CG_ONLY,10));
    }
    @Test void coverageSortingUnknownReferenceAndContextModeAreValidated() {
        for(String text:new String[]{"chrA\t1\t1\t0\t0\t1\n","unknown\t2\t2\t0\t0\t1\n","chrA\t9\t9\t0\t0\t1\n","chrA\t2\t2\t0\t0\t1\nchrA\t2\t2\t0\t0\t1\n"})
            assertThrows(IOException.class,()->coverage(text,Coordinates.ONE_BASED,Contexts.ALL_CX,100));
        assertThrows(IOException.class,()->coverage("chrN\t2\t2\t0\t0\t1\n",Coordinates.ONE_BASED,Contexts.CG_ONLY,100));
        assertThrows(IOException.class,()->coverage("chrA\t2\t2\t0\t0\t1\n",Coordinates.ONE_BASED,Contexts.CG_ONLY,0));
    }
    @Test void gzipIntegrityAndDecodedWholeFileCapacityAreChecked()throws IOException {
        var r=originalContexts();String text="chrA\t2\t+\t1\t2\tCG\tCGT\nchrA\t3\t-\t0\t0\tCG\tCGT\n";Path p=file(text,true);
        assertEquals(2,inspectGenomeWide(p,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.CG_ONLY,2,1000,1000,()->{}).records());
        byte[] raw=Files.readAllBytes(p);raw[raw.length-8]^=1;Files.write(p,raw);assertThrows(IOException.class,()->inspectGenomeWide(p,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.CG_ONLY,2,1000,1000,()->{}));
        Path large=file("chrA\t2\t2\t"+"0".repeat(120)+"\t0\t1\n",true);assertTrue(Files.size(large)<100);
        assertThrows(IOException.class,()->inspectCoverage(large,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.CG_ONLY,2,100,1000,()->{}));
    }
    @Test void zeroBasedCompleteReportUsesPointCoordinates()throws IOException {
        var r=reference("one","ACGTA");Path p=file("one\t1\t+\t0\t0\tCG\tCGT\none\t2\t-\t0\t0\tCG\tCGT\n",false);
        assertEquals(2,inspectGenomeWide(p,r.fasta,r.dictionary,Coordinates.ZERO_BASED,Contexts.CG_ONLY,2,1000,1000,()->{}).records());
        assertThrows(IOException.class,()->inspectGenomeWide(p,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.CG_ONLY,2,1000,1000,()->{}));
    }
    @Test void emptyReferencePopulationAndCompleteContigCapacityRemainExplicit()throws IOException {
        var r=reference("noC","AAAAAA");Path empty=file("",false);assertEquals(0,inspectGenomeWide(empty,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,0,1000,1000,()->{}).records());
        assertThrows(IOException.class,()->inspectGenomeWide(empty,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,0,1000,5,()->{}));
        assertEquals(0,coverage("",Coordinates.ONE_BASED,Contexts.CG_ONLY,0).records());
    }
    @Test void malformedUtf8IsRejectedWithoutReplacement()throws IOException {
        var r=originalContexts();Path p=temp.resolve("bad-encoding");Files.write(p,new byte[]{(byte)0xc3,(byte)0x28});
        assertThrows(IOException.class,()->inspectCoverage(p,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,10,1000,1000,()->{}));
    }
    @Test void completeFinalRowWithoutNewlineIsNotReadTwice()throws IOException {
        assertEquals(1,coverage("chrA\t2\t2\t0\t0\t2",Coordinates.ONE_BASED,Contexts.CG_ONLY,1).records());
    }
    @Test void wholeReportsReconcileAcrossContigOrderingCoordinatesAndUncoveredSites()throws IOException {
        var covered=coverage("chrB\t2\t3\t0\t0\t4\nchrN\t1\t2\t66.6666666666667\t2\t1\nchrA\t1\t2\t33.3333333333333\t1\t2\n",Coordinates.ZERO_BASED,Contexts.ALL_CX,3);
        var genome=genome(whole(),Contexts.ALL_CX,5);assertDoesNotThrow(()->reconcile(covered,genome));
        assertEquals(3,covered.coveredPopulations().size());
        assertThrows(UnsupportedOperationException.class,()->covered.coveredPopulations().clear());
        var boundary=coverage("chrB\t1\t1\t100\t1\t0\nchrB\t3\t3\t0\t0\t4\nchrN\t2\t2\t66.6666666666667\t2\t1\nchrA\t2\t2\t33.3333333333333\t1\t2\n",Coordinates.ONE_BASED,Contexts.ALL_CX,4);
        assertEquals(1,boundary.boundaryRowsWithoutThreeBaseContext());assertDoesNotThrow(()->reconcile(boundary,genome));
    }
    @Test void redistributedCountsWithEqualTotalsMissingCoveredSitesAndStrandSwapsAreRejected()throws IOException {
        var r=reference("one","ACGTA");
        var covered=inspectCoverage(file("one\t2\t2\t25\t1\t3\none\t3\t3\t75\t3\t1\n",false),r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.CG_ONLY,2,1000,1000,()->{});
        for(String text:new String[]{"one\t2\t+\t3\t1\tCG\tCGT\none\t3\t-\t1\t3\tCG\tCGT\n","one\t2\t+\t4\t4\tCG\tCGT\none\t3\t-\t0\t0\tCG\tCGT\n"}) {
            var genome=inspectGenomeWide(file(text,false),r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.CG_ONLY,2,1000,1000,()->{});
            assertEquals(covered.methylated(),genome.methylated());assertEquals(covered.unmethylated(),genome.unmethylated());
            assertThrows(IOException.class,()->reconcile(covered,genome));
        }
    }
    @Test void original020FinalBaseExclusionRequiresExactReleaseAndRetainsCoveredCallsUnassessed()throws IOException {
        var r=reference("one","ACG");Path sparse=file("one\t3\t3\t50\t1\t1\n",false),empty=file("",false);
        for(Release release:new Release[]{Release.BISMARK_0_20_0_TAG,Release.BISMARK_0_20_1}) {
            var covered=inspectCoverage(sparse,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,release,1,1000,1000,()->{});
            var genome=inspectGenomeWide(empty,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,release,0,1000,1000,()->{});
            assertEquals(1,covered.sourceExcludedBoundaryRows());assertEquals(0,covered.boundaryRowsWithoutThreeBaseContext());assertEquals(1,covered.methylated());assertEquals(1,covered.unmethylated());assertEquals(Map.of("CG",1L),covered.contexts());assertDoesNotThrow(()->reconcile(covered,genome));
        }
        assertThrows(IOException.class,()->inspectGenomeWide(empty,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,Release.BISMARK_0_16_2,1,1000,1000,()->{}));
    }
    @Test void exact020PopulationStillRefusesEarlierPrefixesAndExtraFinalBaseRows()throws IOException {
        var r=reference("one","ACGTACG");String both="one\t2\t+\t0\t0\tCG\tCGT\none\t3\t-\t0\t0\tCG\tCGT\n";
        Path good=file(both,false),shorter=file(both.substring(0,both.indexOf("one\t3")),false),extra=file(both+"one\t7\t-\t0\t0\tCG\tCGT\n",false);
        assertEquals(2,inspectGenomeWide(good,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,Release.BISMARK_0_20_1,3,1000,1000,()->{}).records());
        for(Path bad:List.of(shorter,extra))assertThrows(IOException.class,()->inspectGenomeWide(bad,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,Release.BISMARK_0_20_1,3,1000,1000,()->{}));
        assertThrows(IOException.class,()->inspectGenomeWide(good,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,Release.BISMARK_0_16_2,3,1000,1000,()->{}));
    }
    @Test void source020FinalBaseRuleIsUnconditionalAlsoForChhContext()throws IOException {
        var r=reference("one","ATTG");Path empty=file("",false),legacy=file("one\t4\t-\t0\t0\tCHH\tCAA\n",false);
        assertEquals(1,inspectGenomeWide(legacy,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,Release.BISMARK_0_16_2,1,1000,1000,()->{}).records());
        assertEquals(0,inspectGenomeWide(empty,r.fasta,r.dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,Release.BISMARK_0_20_1,1,1000,1000,()->{}).records());
    }
}
