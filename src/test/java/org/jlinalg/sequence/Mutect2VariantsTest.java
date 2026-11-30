/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Mutect2VariantsTest {
    @TempDir Path temp;
    private final Mutect2Variants.Limits limits=new Mutect2Variants.Limits(100,100,1_000_000);
    private Path fixture()throws IOException {
        for(String name:List.of("reference.fasta","reference.fasta.fai","unfiltered.vcf","filtered.vcf")) {
            try(var in=getClass().getResourceAsStream("/org/jlinalg/sequence/mutect2-original-control/"+name)) {
                assertNotNull(in);Files.copy(in,temp.resolve(name));
            }
        }
        return temp;
    }
    private Mutect2Variants.Summary inspect(Mutect2Variants.Limits capacity)throws IOException {
        return Mutect2Variants.inspect(temp.resolve("reference.fasta"),temp.resolve("unfiltered.vcf"),
                temp.resolve("filtered.vcf"),Set.of("NA12878"),capacity,()->{});
    }
    private void replaceRecordText(String name,String from,String to)throws IOException {
        Path p=temp.resolve(name);String s=Files.readString(p);assertTrue(s.contains(from),from);Files.writeString(p,s.replace(from,to));
    }
    @Test void completeOriginalMitochondrialCallAndFilterPass()throws Exception {
        fixture();var s=inspect(limits);assertEquals(8,s.records());assertEquals(12,s.alternateAlleles());
        assertEquals(4,s.passedRecords());assertEquals(4,s.filteredRecords());
        assertEquals(12,s.genotypeAlleleFractions());assertEquals(0,s.missingGenotypeAlleleFractions());
        assertEquals(List.of("NA12878"),s.samples());assertTrue(s.finiteNumericValues()>24);
        assertTrue(s.depthFractionDifferences()>0,"Fitted AF must remain distinct from observed AD ratios");
        assertEquals(4L,s.filterCounts().get("PASS"));
    }
    @Test void omittedFilteredRecordRefusesWholeAssessment()throws Exception {
        fixture();Path p=temp.resolve("filtered.vcf");var lines=Files.readAllLines(p);int i=0;
        while(lines.get(i).startsWith("#"))i++;lines.remove(i);Files.write(p,lines);
        assertThrows(IOException.class,()->inspect(limits));
    }
    @Test void appendedFilteredRecordRefusesWholeAssessment()throws Exception {
        fixture();Path p=temp.resolve("filtered.vcf");String record;
        try(var lines=Files.lines(p)){record=lines.filter(s->!s.startsWith("#")).findFirst().orElseThrow();}
        Files.writeString(p,record+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);
        assertThrows(IOException.class,()->inspect(limits));
    }
    @Test void changedFiniteGenotypeIsDetectedBeyondNumericDomainChecks()throws Exception {
        fixture();replaceRecordText("filtered.vcf",":0.997:",":0.998:");assertThrows(IOException.class,()->inspect(limits));
    }
    @Test void changedFiniteOriginalAnnotationIsDetected()throws Exception {
        fixture();replaceRecordText("filtered.vcf","TLOD=5550.36","TLOD=5550.37");assertThrows(IOException.class,()->inspect(limits));
    }
    @Test void nonfiniteScoresInBothFilesAreRefused()throws Exception {
        fixture();replaceRecordText("unfiltered.vcf","TLOD=5550.36","TLOD=NaN");
        replaceRecordText("filtered.vcf","TLOD=5550.36","TLOD=NaN");assertThrows(IOException.class,()->inspect(limits));
    }
    @Test void nonfiniteFractionsInBothFilesAreRefused()throws Exception {
        fixture();replaceRecordText("unfiltered.vcf",":0.997:",":NaN:");
        replaceRecordText("filtered.vcf",":0.997:",":NaN:");assertThrows(IOException.class,()->inspect(limits));
    }
    @Test void explicitMissingFractionRemainsUnassessable()throws Exception {
        fixture();replaceRecordText("unfiltered.vcf",":0.997:",":.:");
        replaceRecordText("filtered.vcf",":0.997:",":.:");var s=inspect(limits);
        assertEquals(1,s.missingGenotypeAlleleFractions());assertEquals(11,s.genotypeAlleleFractions());
    }
    @Test void capacityFailureNeverAdmitsAPrefix()throws Exception {
        fixture();assertThrows(IOException.class,()->inspect(new Mutect2Variants.Limits(7,100,1_000_000)));
        assertThrows(IOException.class,()->inspect(new Mutect2Variants.Limits(100,3,1_000_000)));
    }
    @Test void unexpectedSampleAndReferenceAreRefused()throws Exception {
        fixture();assertThrows(IOException.class,()->Mutect2Variants.inspect(temp.resolve("reference.fasta"),
                temp.resolve("unfiltered.vcf"),temp.resolve("filtered.vcf"),Set.of("TUMOR"),limits,()->{}));
        replaceRecordText("unfiltered.vcf","chrM\t152\t.\tT\tC","chrM\t152\t.\tA\tC");
        replaceRecordText("filtered.vcf","chrM\t152\t.\tT\tC","chrM\t152\t.\tA\tC");
        assertThrows(IOException.class,()->inspect(limits));
    }
}
