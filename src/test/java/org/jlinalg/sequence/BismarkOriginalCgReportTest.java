/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.sequence.BismarkCytosines.*;
import static org.junit.jupiter.api.Assertions.*;

class BismarkOriginalCgReportTest {
    @TempDir Path temp;
    private Path asset(String name)throws IOException {
        Path out=temp.resolve(name);
        try(var in=getClass().getResourceAsStream("bismark-cg-original-output/"+name)){assertNotNull(in);Files.copy(in,out);}return out;
    }
    private Path reference()throws IOException {
        Path fasta=temp.resolve("reference.fa");
        try(var in=getClass().getResourceAsStream("bismark-lambda/reference.fa")){assertNotNull(in);Files.copy(in,fasta);}
        FastaIndexes.build(fasta).write(Path.of(fasta+".fai"));return fasta;
    }
    private SAMSequenceDictionary dictionary(){return new SAMSequenceDictionary(List.of(new SAMSequenceRecord("gi|9626243|ref|NC_001416.1|",48502)));}
    private Summary coverage(Path file,Path fasta,CoveragePopulation population)throws IOException {
        return inspectCoverage(file,fasta,dictionary(),Coordinates.ONE_BASED,Contexts.CG_ONLY,Release.BISMARK_0_20_0_TAG,population,100000,5000000,100000,()->{});
    }
    private Summary genome(Path file,Path fasta)throws IOException {
        return inspectGenomeWide(file,fasta,dictionary(),Coordinates.ONE_BASED,Contexts.CG_ONLY,Release.BISMARK_0_20_0_TAG,100000,5000000,100000,()->{});
    }
    @Test void wholeOriginalCpgFilesRetainNonReferenceCgCallsAsExplicitlyUnassessed()throws Exception {
        Path fasta=reference();var covered=coverage(asset("coverage.cov.gz"),fasta,CoveragePopulation.ORIGINAL_CPG_FILES);
        var report=genome(asset("cytosines.CpG_report.txt.gz"),fasta);
        assertEquals(6204,covered.records());assertEquals(6224,report.records());
        assertEquals(12,covered.contexts().getOrDefault("CHG",0L)+covered.contexts().getOrDefault("CHH",0L));
        assertEquals(6192,covered.coveredPopulations().values().stream().mapToLong(CoveredPopulation::sites).sum());
        assertDoesNotThrow(()->reconcile(covered,report));
        assertThrows(IOException.class,()->coverage(temp.resolve("coverage.cov.gz"),fasta,CoveragePopulation.REFERENCE_CONTEXT));
    }
    @Test void incompleteWholeOriginalCgReportIsStillRefused()throws Exception {
        Path fasta=reference(),original=asset("cytosines.CpG_report.txt.gz");String text;
        try(var in=new GZIPInputStream(Files.newInputStream(original))){text=new String(in.readAllBytes(),StandardCharsets.UTF_8);}
        String[] rows=text.split("\n");Path shortened=temp.resolve("shortened.txt");Files.writeString(shortened,String.join("\n",Arrays.copyOf(rows,rows.length-1))+"\n");
        assertThrows(IOException.class,()->genome(shortened,fasta));
    }
    @Test void coveredCgCountChangesCannotHideAmongUnassessedNonCgRows()throws Exception {
        Path fasta=reference();var covered=coverage(asset("coverage.cov.gz"),fasta,CoveragePopulation.ORIGINAL_CPG_FILES);
        Path original=asset("cytosines.CpG_report.txt.gz");String text;
        try(var in=new GZIPInputStream(Files.newInputStream(original))){text=new String(in.readAllBytes(),StandardCharsets.UTF_8);}
        var rows=new ArrayList<>(Arrays.asList(text.split("\n")));boolean changed=false;
        for(int i=0;i<rows.size();i++){String[] f=rows.get(i).split("\t");long m=Long.parseLong(f[3]);if(m>0){f[3]=Long.toString(m-1);f[4]=Long.toString(Long.parseLong(f[4])+1);rows.set(i,String.join("\t",f));changed=true;break;}}
        assertTrue(changed);Path changedReport=temp.resolve("changed.txt");Files.writeString(changedReport,String.join("\n",rows)+"\n");var parsed=genome(changedReport,fasta);
        assertThrows(IOException.class,()->reconcile(covered,parsed));
    }
}
