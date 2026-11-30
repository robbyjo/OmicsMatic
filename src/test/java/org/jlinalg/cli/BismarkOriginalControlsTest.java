/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.FastaSequenceIndex;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.BismarkCytosines;
import org.jlinalg.sequence.FastaIndexes;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.sequence.BismarkCytosines.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

/** Opt-in complete public controls from all declared original version/engine profiles. */
class BismarkOriginalControlsTest {
    @Test void allOriginalProfilesReconcileWholeGenomeAndEveryCoveredSite()throws Exception {
        String supplied=System.getenv("JLINALG_BISMARK_ORIGINAL_CONTROLS");
        assumeTrue(supplied!=null&&!supplied.isBlank(),"Original public Bismark source controls not supplied");
        Path parent=Path.of(supplied).toRealPath();var profiles=new TreeSet<String>();int reports=0;
        try(var paths=Files.walk(parent)) {
            for(Path completed:paths.filter(p->p.getFileName().toString().equals("COMPLETED.json")).toList()) {
                var result=object(json(completed,1048576));
                if(!"ORIGINAL_BISMARK_WHOLE_PUBLIC_CONTROLS_COMPLETE".equals(result.get("status")))continue;
                assertTrue(profiles.add(text(result.get("bismark"))+"/"+text(result.get("aligner"))),"Duplicate original profile");
                assertEquals(Boolean.FALSE,result.get("subset_performed"));
                Path root=completed.getParent();Path fasta=root.resolve(text(result.get("reference"))),fai=root.resolve(text(result.get("reference_index")));
                FastaIndexes.validate(fasta,fai);var dictionary=new SAMSequenceDictionary();
                for(var entry:new FastaSequenceIndex(fai))dictionary.addSequence(new SAMSequenceRecord(entry.getContig(),Math.toIntExact(entry.getSize())));
                var original=object(object(json(root.resolve("PUBLIC-CONTROLS.json"),1048576)).get("original_inputs"));
                var expectedReference=object(original.get("reference"));var actualReference=pin(fasta,10000000,()->{});
                assertEquals(text(expectedReference.get("sha256")),actualReference.sha256());
                assertEquals(((Number)expectedReference.get("bytes")).longValue(),actualReference.bytes());
                var controls=new TreeSet<String>();
                for(Object item:list(result.get("outputs"))) {
                    var output=object(item);assertTrue(controls.add(text(output.get("control"))));
                    Path coverage=root.resolve(text(output.get("coverage"))),genome=root.resolve(text(output.get("cytosines")));
                    for(var pair:Map.of(coverage,object(output.get("coverage_pin")),genome,object(output.get("cytosines_pin"))).entrySet()) {
                        var actual=pin(pair.getKey(),100000000,()->{});assertEquals(text(pair.getValue().get("sha256")),actual.sha256());
                        assertEquals(((Number)pair.getValue().get("bytes")).longValue(),actual.bytes());
                    }
                    var release=BismarkToolsCli.release(result.get("bismark"));
                    var sparse=inspectCoverage(coverage,fasta,dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,release,10000000,100000000,10000000,()->{});
                    var complete=inspectGenomeWide(genome,fasta,dictionary,Coordinates.ONE_BASED,Contexts.ALL_CX,release,10000000,100000000,10000000,()->{});
                    assertTrue(complete.records()>0);assertTrue(sparse.records()>0);BismarkCytosines.reconcile(sparse,complete);reports++;
                }
                assertEquals(Set.of("paired-directional","single-pbat","single-directional"),controls);
            }
        }
        assertEquals(Set.of("0.16.2/bowtie2-2.4.1","0.20.0/bowtie2-2.3.0","0.20.1/bowtie2-2.3.0","0.20.0/bowtie-1.3.1","0.20.1/bowtie-1.3.1"),profiles);
        assertEquals(15,reports);
    }
}
