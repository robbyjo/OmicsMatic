/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;
import htsjdk.samtools.*;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.vcf.VCFFileReader;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.io.IOException;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.sequence.Strelka2Variants.Kind.*;

class Strelka2VariantsTest {
    @TempDir Path temp;
    Path fixture(String name)throws Exception {return Path.of(Objects.requireNonNull(getClass().getResource("strelka2-original-control/"+name)).toURI());}
    SAMSequenceDictionary dictionary(){return new SAMSequenceDictionary(List.of(new SAMSequenceRecord("demo20",5000)));}
    Strelka2Variants.Summary inspect(Path p,Strelka2Variants.Kind kind,long max)throws Exception {
        return Strelka2Variants.inspect(p,fixture("demo20.fa"),dictionary(),kind,true,max,1048576,()->{});
    }
    Path changed(String file,String from,String to)throws Exception {
        String original=Files.readString(fixture(file));assertTrue(original.contains(from));var p=temp.resolve(file);Files.writeString(p,original.replace(from,to));return p;
    }
    @Test void completeOriginalSnvPopulationAndLowEvsRecordAreRetained()throws Exception {
        var summary=inspect(fixture("somatic.snvs.vcf"),SNV,17);
        assertEquals(17,summary.records());assertEquals(16,summary.passedRecords());assertEquals(1,summary.filteredRecords());
        assertEquals(1L,summary.filterCounts().get("LowEVS"));assertEquals(List.of("NORMAL","TUMOR"),summary.samples());
        assertEquals(136,summary.tierPairs());assertEquals(34,summary.tier1Fractions());assertEquals(0,summary.zeroTier1Denominators());
        assertTrue(summary.canonicalRecordsSha256().matches("[a-f0-9]{64}"));
    }
    @Test void completeOriginalIndelPopulationKeepsBothTiers()throws Exception {
        var summary=inspect(fixture("somatic.indels.vcf"),INDEL,2);
        assertEquals(2,summary.records());assertEquals(2,summary.passedRecords());assertEquals(12,summary.tierPairs());assertEquals(4,summary.tier1Fractions());
    }
    @Test void originalIndelFractionUsesTier1RefPlusAltRatherThanDpOrOtherReads()throws Exception {
        try(var r=new VCFFileReader(fixture("somatic.indels.vcf"),false);var i=r.iterator()) {
            var first=i.next();assertEquals(20,first.getGenotype("TUMOR").getDP());
            assertEquals(8.0/19,Strelka2Variants.tier1Fraction(first,"TUMOR",INDEL).orElseThrow(),0);
            var second=i.next();assertEquals(20.0/38,Strelka2Variants.tier1Fraction(second,"TUMOR",INDEL).orElseThrow(),0);
        }
    }
    @Test void originalSnvFractionSelectsTheActualReferenceAndAlternateBases()throws Exception {
        try(var r=new VCFFileReader(fixture("somatic.snvs.vcf"),false);var i=r.iterator()) {
            var first=i.next();assertEquals(0.5,Strelka2Variants.tier1Fraction(first,"TUMOR",SNV).orElseThrow(),0);
            assertEquals(0,Strelka2Variants.tier1Fraction(first,"NORMAL",SNV).orElseThrow(),0);
        }
    }
    @Test void countFractionLeavesZeroUnavailableAndRejectsOverflowAndNegativeCounts() {
        var v=new VariantContextBuilder("test","demo20",991,991,List.of(Allele.create("C",true),Allele.create("G")))
                .genotypes(new GenotypeBuilder("TUMOR").DP(0).attribute("CU",List.of(0,0)).attribute("GU",List.of(0,0)).make()).make();
        assertTrue(Strelka2Variants.tier1Fraction(v,"TUMOR",SNV).isEmpty());
        var overflow=new VariantContextBuilder(v).genotypes(new GenotypeBuilder(v.getGenotype("TUMOR")).attribute("CU",List.of(Long.MAX_VALUE,0)).attribute("GU",List.of(1,1)).make()).make();
        assertThrows(ArithmeticException.class,()->Strelka2Variants.tier1Fraction(overflow,"TUMOR",SNV));
        var negative=new VariantContextBuilder(v).genotypes(new GenotypeBuilder(v.getGenotype("TUMOR")).attribute("CU",List.of(-1,0)).make()).make();
        assertThrows(IllegalArgumentException.class,()->Strelka2Variants.tier1Fraction(negative,"TUMOR",SNV));
    }
    @Test void nonfiniteOriginalScoresAndOtherNumericAnnotationsRefuseRepair()throws Exception {
        assertThrows(IOException.class,()->inspect(changed("somatic.snvs.vcf","SomaticEVS=9.44","SomaticEVS=NaN"),SNV,17));
        assertThrows(IOException.class,()->inspect(changed("somatic.indels.vcf","MQ=59.52","MQ=Infinity"),INDEL,2));
    }
    @Test void negativeDepthAndLostSecondTierAreInvalid()throws Exception {
        assertThrows(IOException.class,()->inspect(changed("somatic.snvs.vcf","\t12:0:0:0:0,0:12,12:","\t-12:0:0:0:0,0:12,12:"),SNV,17));
        assertThrows(IOException.class,()->inspect(changed("somatic.snvs.vcf","\t12:0:0:0:0,0:12,12:","\t12:0:0:0:0,0:12:"),SNV,17));
    }
    @Test void namespaceAndOutputTypeRemainOriginal()throws Exception {
        assertThrows(IOException.class,()->inspect(changed("somatic.snvs.vcf","\tNORMAL\tTUMOR","\tCONTROL\tTUMOR"),SNV,17));
        assertThrows(IOException.class,()->inspect(fixture("somatic.snvs.vcf"),INDEL,17));
        assertThrows(IOException.class,()->inspect(fixture("somatic.indels.vcf"),SNV,2));
    }
    @Test void wholeFileAndRecordCapsAdmitNoPrefix()throws Exception {
        assertThrows(IOException.class,()->inspect(fixture("somatic.snvs.vcf"),SNV,16));
        assertThrows(IOException.class,()->Strelka2Variants.inspect(fixture("somatic.snvs.vcf"),fixture("demo20.fa"),dictionary(),SNV,true,17,1,()->{}));
    }
    @Test void criticalScoreAndActualReferenceAllelesAreRequired()throws Exception {
        assertThrows(IOException.class,()->inspect(changed("somatic.snvs.vcf","QSS_NT=21;",""),SNV,17));
        assertThrows(IOException.class,()->inspect(changed("somatic.snvs.vcf","demo20\t991\t.\tC\tG","demo20\t991\t.\tA\tG"),SNV,17));
    }
    @Test void nativeDigestChangesForFiniteSourceRecordAlteration()throws Exception {
        var original=inspect(fixture("somatic.snvs.vcf"),SNV,17);
        var modified=inspect(changed("somatic.snvs.vcf","SomaticEVS=9.44","SomaticEVS=9.45"),SNV,17);
        assertNotEquals(original.canonicalRecordsSha256(),modified.canonicalRecordsSha256());assertEquals(original.records(),modified.records());
    }
    @Test void inputFilesAreNeverRewritten()throws Exception {
        var p=fixture("somatic.snvs.vcf");byte[] before=Files.readAllBytes(p);inspect(p,SNV,17);assertArrayEquals(before,Files.readAllBytes(p));
    }
    Set<Strelka2Variants.ForcedSite> originalForcedSites(){return Set.of(new Strelka2Variants.ForcedSite("demo20",100),new Strelka2Variants.ForcedSite("demo20",991),new Strelka2Variants.ForcedSite("demo20",4500));}
    @Test void wholeOriginalForcedOutputRetainsReferenceOnlyRowsAndMissingFractions()throws Exception {
        var result=Strelka2Variants.inspect(fixture("forced.somatic.snvs.vcf"),fixture("demo20.fa"),dictionary(),SNV,true,originalForcedSites(),19,1048576,()->{});
        assertEquals(19,result.records());assertEquals(16,result.passedRecords());assertEquals(3,result.filteredRecords());assertEquals(2,result.referenceOnlyForcedRecords());assertEquals(4,result.missingAlternateFractions());assertEquals(34,result.tier1Fractions());assertEquals(0,result.zeroTier1Denominators());
    }
    @Test void referenceOnlyOutputMustMatchAnActuallyDeclaredForcedSite()throws Exception {
        assertThrows(IOException.class,()->inspect(fixture("forced.somatic.snvs.vcf"),SNV,19));
        assertThrows(IOException.class,()->Strelka2Variants.inspect(fixture("forced.somatic.snvs.vcf"),fixture("demo20.fa"),dictionary(),SNV,true,Set.of(new Strelka2Variants.ForcedSite("demo20",991)),19,1048576,()->{}));
    }
    @Test void originalMissingAlternateNeverBecomesAfZero()throws Exception {
        try(var r=new VCFFileReader(fixture("forced.somatic.snvs.vcf"),false);var i=r.iterator()) {
            var first=i.next();assertEquals(1,first.getNAlleles());assertEquals(100,first.getStart());
            assertTrue(Strelka2Variants.tier1Fraction(first,"NORMAL",SNV).isEmpty());assertTrue(Strelka2Variants.tier1Fraction(first,"TUMOR",SNV).isEmpty());
        }
    }
    @Test void originalForcedSnvSelectsActualAlternateRatherThanRequestedAlternate()throws Exception {
        try(var r=new VCFFileReader(fixture("forced.somatic.snvs.vcf"),false);var i=r.iterator()) {
            i.next();var called=i.next();assertEquals(991,called.getStart());assertEquals("G",called.getAlternateAllele(0).getBaseString());
            assertEquals(0.5,Strelka2Variants.tier1Fraction(called,"TUMOR",SNV).orElseThrow(),0);
        }
    }
}
