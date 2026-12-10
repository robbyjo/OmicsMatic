/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Bowtie1OriginalTest {
    @TempDir Path temp;
    private int run(String op,String... args){
        try(var io=new PrintStream(new ByteArrayOutputStream())){return Bowtie1Original.run(op,args,io,io);}
    }
    @Test void reportsAllThreeOriginalCommands(){
        for(String op:new String[]{"build-original","inspect-original","align-original"})assertEquals(0,run(op,"--help"));
        assertTrue(Bowtie1Original.HELP.contains("--seed-mismatches"));
        assertTrue(Bowtie1Original.HELP.contains("1.0.0"));
    }
    @Test void buildRequiresInputAndSkipsMissingReferences() throws Exception{
        Path empty=temp.resolve("empty");
        assertEquals(2,run("build-original","--out",empty.toString()));
        assertTrue(Files.readString(empty.resolve("WARNINGS.md")).contains("--reference"));
        Path seen=Files.writeString(temp.resolve("r.fa"),">read\nACGT\n");
        Path out=temp.resolve("missing");
        assertEquals(3,run("build-original","--reference",seen.toString(),"--reference",temp.resolve("missing.fa").toString(),"--out",out.toString()));
        assertFalse(Files.exists(out.resolve("index.1.ebwt")));
    }
    @Test void seedAndEndToEndModesAreMutuallyExclusive() throws Exception{
        Path out=temp.resolve("conflict");
        assertEquals(2,run("align-original","--index","index","--mismatches","2","--seed-length","24","--reads","r.fq","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("seed-mode"));
    }
    @Test void reportOptionsPreserveBestStratumRequirement() throws Exception{
        Path out=temp.resolve("strata");
        assertEquals(2,run("align-original","--index","index","--reads","r.fq","--strata","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--best"));
    }
    @Test void distinguishesSamplingFromSuppression() throws Exception{
        Path out=temp.resolve("twolimits");
        assertEquals(2,run("align-original","--index","index","--reads","r.fq","--sample-over","1","--suppress-over","1","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--sample-over"));
    }
    @Test void missingReadsSkipWithNoAlignmentOutputs() throws Exception{
        Path out=temp.resolve("no-reads");
        assertEquals(3,run("align-original","--index","index","--reads",temp.resolve("absent.fastq").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("absent.fastq"));
        assertFalse(Files.exists(out.resolve("alignments.sam")));
    }
}
