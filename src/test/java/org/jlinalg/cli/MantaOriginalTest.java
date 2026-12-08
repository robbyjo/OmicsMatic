/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MantaOriginalTest {
    @TempDir Path tmp;
    @Test void modelsRequireBiologicallyValidRoleCombinations() {
        assertEquals("paired",MantaOriginal.mode(Map.of("tumor","t","normal","n")));
        assertEquals("germline",MantaOriginal.mode(Map.of("mode","germline","normals","family")));
        assertEquals("tumor-only",MantaOriginal.mode(Map.of("mode","tumor-only","tumor","t")));
        assertThrows(IllegalArgumentException.class,()->MantaOriginal.mode(Map.of("tumor","t")));
        assertThrows(IllegalArgumentException.class,()->MantaOriginal.mode(Map.of("mode","germline","normal","n","normals","family")));
    }
    @Test void originalRegionsAreOneBasedAndInclusive() throws Exception {
        var ref=Map.of("8",80,"11",110);
        assertEquals(List.of("8:1-80","11"),MantaOriginal.regions("8:1-80,11",ref));
        assertThrows(IOException.class,()->MantaOriginal.regions("8:0-20",ref));
        assertThrows(IOException.class,()->MantaOriginal.regions("11:15-111",ref));
        assertThrows(IOException.class,()->MantaOriginal.regions("chr8",ref));
    }
    @Test void distinguishUnassessedCandidatesFromFilteredRecords() throws Exception {
        String hdr="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n";
        StringBuilder txt=new StringBuilder(hdr);
        for(String filter:List.of(".","PASS","MinSomaticScore"))txt.append("8\t123\tx\tN\t<DEL>\t.\t"+filter+"\tSVTYPE=DEL\tPR\t1,2\t3,4\n");
        var records=MantaOriginal.summarize(new BufferedReader(new StringReader(txt.toString())));
        assertEquals(3,records.records());assertEquals(1,records.pass());assertEquals(1,records.unassessed());
        assertEquals(List.of("NORMAL","TUMOR"),records.samples());assertEquals(123,records.firstPos());
        var none=MantaOriginal.summarize(new BufferedReader(new StringReader(hdr)));assertEquals(0,none.records());
    }
    @Test void partialVcfFailsVerification() {
        String broken="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n8\t123\tx\tN\n";
        assertThrows(IOException.class,()->MantaOriginal.summarize(new BufferedReader(new StringReader(broken))));
    }
    @Test void rejectedSupplementaryReferenceHasActionableDiagnosis() {
        assertNull(MantaOriginal.supplementaryReferenceError("Starting an original workflow"));
        String error=MantaOriginal.supplementaryReferenceError("std::exception::what: Split alignment segment maps to an unknown chromosome: 'chr2'");
        assertTrue(error.contains("'chr2'"));assertTrue(error.contains("complete matching alignment dictionary and FASTA"));
    }
    @Test void missingRuntimeExplainsHowToRestore() throws Exception {
        Path target=tmp.resolve("skip");ByteArrayOutputStream error=new ByteArrayOutputStream();
        int code=MantaOriginal.run("original-call",new String[]{"--mode","paired","--normal","n.bam","--tumor","t.bam","--config-manta",tmp.resolve("absent.py").toString(),"--out",target.toString()},System.out,new PrintStream(error));
        assertEquals(3,code);assertTrue(error.toString().contains("SKIP3."));assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("--config-manta"));
        assertFalse(Files.exists(target.resolve("original")));
    }
}
