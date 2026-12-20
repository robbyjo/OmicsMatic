/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class ProteinGroupsAuditTest {
    @TempDir Path root;
    private static final String HEADER="Protein IDs\tPeptides Sample B\tPeptides A\tSequence coverage A [%]"
            +"\tSequence coverage Sample B [%]\tIntensity\tIntensity A\tIntensity Sample B\tMS/MS count";
    private static final String FIRST="P1;CON__X\t1\t0\t0\t0.5\t1.00E+2\t0\t99.99999\t2";
    private static final String SECOND="P2\t1\t2\t12\t0\t10\t1e1\t0\t1";
    private static final String INPUT=HEADER+"\n"+FIRST+"\n"+SECOND+"\n";
    private static final String[] FILES={"measurements","groups","samples","intensity","peptides","coverage"};
    private Path dest;
    private String log;

    private void run(String data,String format,int expected) throws IOException {
        String id=UUID.randomUUID().toString();
        Path source=root.resolve(id+".txt.gz");
        dest=root.resolve(id);
        if (data!=null) try (var z=new GZIPOutputStream(Files.newOutputStream(source))) {
            z.write(data.getBytes(UTF_8));
        }
        var b=new ByteArrayOutputStream();
        try (var stream=new PrintStream(b,true,UTF_8)) {
            int code=ProteinGroupsCli.run(new String[]{"audit","--format",format,"--input",source.toString(),
                    "--out",dest.toString()},stream,stream);
            log=b.toString(UTF_8);
            assertEquals(expected,code,log);
        }
        assertFalse(Files.exists(dest.resolve("work")));
        for (String s:FILES) assertEquals(expected==0,Files.exists(dest.resolve(s+".tsv")),s);
        assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        if (expected>0) assertTrue(log.contains(expected==3?"SKIP3":"FAIL2"),log);
    }

    private List<String> lines(String file) throws IOException {
        return Files.readAllLines(dest.resolve(file+".tsv"));
    }

    @Test void alignByExactSampleAndKeepPublishedAndDerivedValues() throws Exception {
        run("\ufeff"+INPUT,"tsv",0);
        assertEquals(List.of("ROW\tPROTEIN_IDS\tSample B\tA","2\tP1;CON__X\t99.99999\t0","3\tP2\t0\t1e1"),lines("intensity"));
        assertEquals("2\tP1;CON__X\t0.5\t0",lines("coverage").get(1));
        assertEquals("2\tP1;CON__X\t1\t0",lines("peptides").get(1));
        assertEquals("2\tP1;CON__X\tNA\tNA\t2\t1\t0\tNA\tNA\tNA\t2\t1.00E+2\t99.99999\t0.00001\tDIFFERENT",lines("groups").get(1));
        assertTrue(lines("groups").get(2).endsWith("\t10\t10\t0\tMATCH"));
        assertEquals("3\tSample B\t1\t0\t0\t1\t0\t0",lines("measurements").get(3));
        assertEquals("Sample B\t2\t2\t1\t1\t1\t0\t1\t0\t0\t0\t99.99999",lines("samples").get(1));
        assertTrue(log.contains("reported totals differ") && log.contains("positive peptide counts with zero"),log);
    }

    @Test void noBinaryRoundingOfLargeDecimals() throws Exception {
        String data=HEADER+"\nP\t2\t3\t0.1\t8\t9007199254740993\t9007199254740992.99999\t0.00002\t0\n";
        run(data,"tsv",0);
        assertTrue(lines("groups").get(1).endsWith("\t9007199254740993.00001\t-0.00001\tDIFFERENT"));
    }

    @Test void flagsAndPrefixHintsAreIndependentAndNamesAreLiteral() throws Exception {
        String head=HEADER+"\tGene names\tProtein names\tReverse\tPotential contaminant\tOnly identified by site";
        String row=FIRST.replace("P1;","REV__X;")+"\tGene1;Gene2\t Name\t+\t\t+";
        run(head+"\n"+row+"\n"+row+"\n","tsv",0);
        assertEquals(3,lines("groups").size());
        assertTrue(lines("groups").get(1).startsWith("2\tREV__X;CON__X\tGene1;Gene2\t Name\t2\t1\t1\t+\t\t+\t"));
        assertTrue(lines("groups").get(2).startsWith("3\tREV__X;CON__X"));
        assertTrue(log.contains("2 flagged groups"),log);
        run(head+"\n"+row.replace("\t+\t\t+","\t+\tno\t+"),"tsv",2);
    }

    @Test void blankAndNAValuesDoNotBecomeZeros() throws Exception {
        run(HEADER+"\nP\t\t0\tNA\t0\t19\t19\tNA\t\nQ\t1\t2\t3\t4\tNA\t0\t\t3\n","tsv",0);
        assertEquals("Sample B\t2\t1\t1\t0\t0\t0\t0\t1\t0\t2\tNA",lines("samples").get(1));
        assertEquals("A\t2\t1\t1\t1\t1\t1\t0\t0\t1\t0\t19",lines("samples").get(2));
        assertTrue(lines("groups").get(1).endsWith("\t19\tNA\tNA\tINCOMPLETE"));
        assertEquals("2\tSample B\t\t0\tNA\tNA\t0\tNA",lines("measurements").get(1));
        assertEquals("2\tP\tNA\t19",lines("intensity").get(1));
        assertEquals("3\tQ\t\t0",lines("intensity").get(2));
        assertTrue(log.contains("incomplete total"),log);
        run(HEADER+"\n"+FIRST.replace("1.00E+2","NA"),"tsv",0);
        assertTrue(lines("groups").get(1).endsWith("\tNA\t99.99999\tNA\tINCOMPLETE"));
    }

    @Test void rejectMissingOrAmbiguousColumnsAndMalformedCounts() throws Exception {
        for (String value:List.of(INPUT.replace("Intensity A","Intensity X"),INPUT.replace("Peptides A","Peptides Sample B"),
                INPUT.replace("Peptides A","Peptides  A"),INPUT.replace("MS/MS count","Scan count"),
                INPUT.replace("Sequence coverage A [%]","Sequence coverage A"),HEADER+"\n",
                INPUT.replace("P1;","P1;;"),INPUT.replace("P1;CON__X","NA"),
                INPUT.replace("0.5","101"),INPUT.replace("99.99999","Infinity"),
                INPUT.replace("99.99999","1e99999999"),INPUT.replace("99.99999","-1"),
                INPUT.replace("P2\t1","P2\t1.5"),INPUT.replace("0\t1e1\t0\t1","0\t1e1\t0\t-1"),
                INPUT+"bad\tline\n")) run(value,"tsv",2);
    }

    @Test void wrongWorkbookIsDistinctFromUnavailableInput() throws Exception {
        run(INPUT,"p014",2);
        assertTrue(log.contains("Supplementary Table 15"),log);
        run(null,"p014",3);
        run(INPUT,"xlsx",2);
        assertTrue(log.contains("--format"),log);
    }

    @Test void helpKeepsExistingOperations() {
        var b=new ByteArrayOutputStream();
        try (var s=new PrintStream(b,true,UTF_8)) {
            assertEquals(0,ProteinGroupsCli.run(new String[]{"--help"},s,s));
        }
        assertTrue(b.toString(UTF_8).contains("protein-groups audit --format tsv|p014"));
        assertTrue(b.toString(UTF_8).contains("protein-groups ibaq|tmt"));
    }
}
