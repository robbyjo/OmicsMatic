/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Apex2rCliTest {
    @TempDir Path dir;
    private int run(String...args) {return Apex2rCli.run(args,System.out,System.err);}
    @Test void handlesHelpAndUnknownOptions() {
        assertEquals(0,run("isolate-original","--help"));
        assertEquals(2,run("invented"));
        assertEquals(2,run("isolate-original","--invented","1"));
        assertNotNull(Apex2rCli.class.getResource("/org/jlinalg/cli/apex2r-isolate.R"));
    }
    @Test void missingOriginalProducesActionableSkipWithoutResults() throws Exception {
        Path out=dir.resolve("out");
        assertEquals(3,run("isolate-original","--model","homogeneous","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_apex2r.py"));
        assertFalse(Files.exists(out.resolve("isolated.tsv")));
    }
    @Test void validatesUniqueLeadsAndAtLeastTwoPerGene() throws Exception {
        Path file=dir.resolve("s");
        Files.writeString(file,"gene\tvariant\ng\ta\ng\tb\n"); Apex2rCli.validateSignals(file);
        Files.writeString(file,"gene\tvariant\ng\ta\ng\ta\n"); assertThrows(IOException.class,()->Apex2rCli.validateSignals(file));
        Files.writeString(file,"gene\tvariant\ng\ta\n"); assertThrows(IOException.class,()->Apex2rCli.validateSignals(file));
    }
    @Test void resolvesPrefixesRelativeToInputAndRequiresAllMembers() throws Exception {
        Path sub=Files.createDirectory(dir.resolve("folder with spaces")), f=sub.resolve("s"), target=dir.resolve("normalized");
        Files.writeString(f,"study\tprefix\nA\tcohort\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->Apex2rCli.normalizeStudies(f,target,new HashMap<>()));
        for(String ext:List.of("vcov.bin","vcov.idx.gz","cis_gene_table.txt.gz","cis_sumstats.txt.gz"))
            Files.writeString(sub.resolve("cohort."+ext),"test");
        var m=new HashMap<String,Object>(); Apex2rCli.normalizeStudies(f,target,m);
        assertTrue(Files.readString(target).contains(sub.resolve("cohort").toString()));
        assertNotNull(m.get("cohort_files_sha256"));
        Files.writeString(f,"study\tprefix\nA\tcohort\nB\tcohort\n");
        assertThrows(IOException.class,()->Apex2rCli.normalizeStudies(f,target,m));
    }
}
