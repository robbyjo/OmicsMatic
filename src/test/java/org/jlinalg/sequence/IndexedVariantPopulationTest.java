/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;
import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.*;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.variantcontext.writer.*;
import htsjdk.variant.vcf.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IndexedVariantPopulationTest {
    @TempDir Path temp;
    final String dna="ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    SAMSequenceDictionary dictionary;Path fasta;
    void reference()throws IOException {
        fasta=temp.resolve("reference.fasta");Files.writeString(fasta,">chrTest\n"+dna+"\n");
        FastaIndexes.build(fasta).write(Path.of(fasta+".fai"));dictionary=new SAMSequenceDictionary(List.of(new SAMSequenceRecord("chrTest",dna.length())));
    }
    Path vcf(String name,boolean empty,boolean omitAf,double frequency,boolean wrongRef)throws IOException {
        var fields=new LinkedHashSet<VCFHeaderLine>();fields.add(new VCFInfoHeaderLine("AF",VCFHeaderLineCount.A,VCFHeaderLineType.Float,"Authored control frequency"));
        var header=new VCFHeader(fields);header.setSequenceDictionary(dictionary);Path path=temp.resolve(name.endsWith(".gz")?name.substring(0,name.length()-3)+".vcf.gz":name+".vcf");
        try(var writer=new VariantContextWriterBuilder().setOutputPath(path).setReferenceDictionary(dictionary).setOption(Options.INDEX_ON_THE_FLY).build()) {
            writer.writeHeader(header);
            if(!empty)for(int position:new int[]{3,15}) {
                var allele=List.of(Allele.create(wrongRef?"T":"G",true),Allele.create("A",false));
                var v=new VariantContextBuilder("authored","chrTest",position,position,allele).passFilters();
                if(!omitAf)v.attribute("AF",frequency);writer.add(v.make());
            }
        }
        return path;
    }
    @Test void allResourceRecordsAndRefBasesAreReplayedThroughTheirIndex()throws Exception {
        reference();Path v=vcf("valid",false,false,.2,false);var s=IndexedVariantPopulation.inspect(v,fasta,dictionary,true,10,()->{});
        assertEquals(2L,s.get("records"));assertEquals(2L,s.get("finite_germline_AF_values"));
        assertEquals(true,s.get("complete_per_contig_index_population_verified"));assertEquals(false,s.get("every_possible_subinterval_index_proven"));
    }
    @Test void missingGermlineAfCannotBeInvented()throws Exception {
        reference();Path v=vcf("missing",false,true,.2,false);
        assertThrows(IOException.class,()->IndexedVariantPopulation.inspect(v,fasta,dictionary,true,10,()->{}));
    }
    @Test void ponMembershipDoesNotRequireOrInventPopulationFrequency()throws Exception {
        reference();Path v=vcf("pon",false,true,.2,false);var s=IndexedVariantPopulation.inspect(v,fasta,dictionary,false,10,()->{});
        assertEquals(2L,s.get("records"));assertEquals(0L,s.get("finite_germline_AF_values"));assertEquals(false,s.get("germline_AF_required"));
    }
    @Test void nonfiniteResourcePriorIsRefused()throws Exception {
        reference();Path v=vcf("nan",false,false,Double.NaN,false);
        assertThrows(IOException.class,()->IndexedVariantPopulation.inspect(v,fasta,dictionary,true,10,()->{}));
    }
    @Test void indexFromAnEmptyPopulationCannotHideCompleteOriginalRecords()throws Exception {
        reference();Path v=vcf("actual",false,false,.2,false),empty=vcf("empty",true,false,.2,false);
        Files.copy(Path.of(empty+".idx"),Path.of(v+".idx"),StandardCopyOption.REPLACE_EXISTING);
        assertThrows(IOException.class,()->IndexedVariantPopulation.inspect(v,fasta,dictionary,true,10,()->{}));
    }
    @Test void mismatchedRefIsRefusedBeforeModelFitting()throws Exception {
        reference();Path v=vcf("badref",false,false,.2,true);
        assertThrows(IOException.class,()->IndexedVariantPopulation.inspect(v,fasta,dictionary,true,10,()->{}));
    }
    @Test void wholeRecordCapacityNeverAdmitsAPrefix()throws Exception {
        reference();Path v=vcf("capacity",false,false,.2,false);
        assertThrows(IOException.class,()->IndexedVariantPopulation.inspect(v,fasta,dictionary,true,1,()->{}));
    }
    @Test void completeBgzfResourceAndTabixIndexAreReplayed()throws Exception {
        reference();Path v=vcf("compressed.gz",false,false,.2,false);
        assertTrue(Files.isRegularFile(Path.of(v+".tbi")));
        var result=IndexedVariantPopulation.inspect(v,fasta,dictionary,true,10,()->{});
        assertEquals(2L,result.get("records"));assertEquals(true,result.get("complete_per_contig_index_population_verified"));
    }
    @Test void genuinelyEmptyIndexedPopulationIsDifferentFromAStaleIndex()throws Exception {
        reference();Path v=vcf("empty-valid",true,false,.2,false);
        var result=IndexedVariantPopulation.inspect(v,fasta,dictionary,true,10,()->{});
        assertEquals(0L,result.get("records"));assertEquals(true,result.get("complete_per_contig_index_population_verified"));
    }
}
