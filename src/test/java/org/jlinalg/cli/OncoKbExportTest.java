/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class OncoKbExportTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private int run(String result,Path input,String... extras) {
        var args=new ArrayList<>(List.of("select-annotated","--input",input.toString(),"--out",dir.resolve(result).toString()));
        args.addAll(List.of(extras));
        return OncoKbCli.run(args.toArray(String[]::new),new PrintStream(messages),new PrintStream(messages));
    }
    @Test void compressedAnnotatedRowsKeepSourceOrderAndLiteralColumns() throws Exception {
        Path p=dir.resolve("input.tsv.gz");
        try(var gzip=new GZIPOutputStream(Files.newOutputStream(p))){
            gzip.write(("\ufeff#version 2.4\nID\tONCOGENIC\tEffect\n1\tUnknown\tOncogenic\n"+
                    "2\tLikely Oncogenic\tUnknown\n2\tLikely Oncogenic\tUnknown\n"+
                    "3\t\tLikely Oncogenic\n4\tOncogenic\tNeutral\n").getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0,run("result",p,"--data-version","study 3.9"),messages.toString());
        assertEquals(List.of("ID\tONCOGENIC\tEffect","2\tLikely Oncogenic\tUnknown","2\tLikely Oncogenic\tUnknown",
                "4\tOncogenic\tNeutral"),Files.readAllLines(dir.resolve("result/selected.tsv")));
        String counts=Files.readString(dir.resolve("result/counts.tsv"));
        assertTrue(counts.contains("OTHER_LABEL\tUnknown\t1"));assertTrue(counts.contains("NO_LABEL\t\t1"));
        assertEquals(6,Files.readAllLines(dir.resolve("result/rows.tsv")).size());
    }
    @Test void matchesCompleteAlleleAndTumorKeysAndKeepsAmbiguousEventsUnselected() throws Exception {
        Path p=dir.resolve("input.tsv"),lookup=dir.resolve("lookups.tsv");
        String h="GENE\tALT\tTUMOR";
        Files.writeString(p,h+"\nBR1\tP1\tA\nBR1\tP1\tB\nBR1\tP2\tC\nBR1\tP1\t\nBR1\tP3\tC\n");
        Files.writeString(lookup,h+"\tONCOGENIC\nBR1\tP1\tA\tOncogenic\nBR1\tP1\tA\tOncogenic\n"+
                "BR1\tP1\tB\tOncogenic\nBR1\tP1\tB\tUnknown\nBR1\tP3\tC\tLikely Neutral\nBR1\t.\tC\tOncogenic\n");
        assertEquals(0,run("joined",p,"--annotations",lookup.toString(),"--keys","GENE,ALT,TUMOR"),messages.toString());
        var audit=Files.readAllLines(dir.resolve("joined/rows.tsv"));
        assertEquals("1\tMATCHED\t2\tOncogenic\tRETAINED",audit.get(1));
        assertEquals("2\tCONFLICTING_LABELS\t2\t\tCONFLICTING_LABELS",audit.get(2));
        assertTrue(audit.get(3).contains("UNMATCHED"));assertTrue(audit.get(4).contains("INCOMPLETE_KEY"));
        assertEquals(List.of(h+"\tONCOKB_MATCHED_LABEL","BR1\tP1\tA\tOncogenic"),Files.readAllLines(dir.resolve("joined/selected.tsv")));
        assertTrue(Files.readString(dir.resolve("joined/WARNINGS.md")).contains("conflicting annotation labels: 1"));
    }
    @Test void suppliedClassificationNamesAndQuotedCellsArePreserved() throws Exception {
        Path p=dir.resolve("source.tsv");
        Files.writeString(p,"event\tstudy label\n\"A\tB\"\tProbably oncogenic\nC\tOther\n");
        assertEquals(0,run("custom",p,"--keep-labels","Probably oncogenic","--label-column","study label"));
        assertTrue(Files.readString(dir.resolve("custom/selected.tsv")).contains("\"A\tB\"\tProbably oncogenic"));
    }
    @Test void burdenCountsConsistentEventsOnceAndReportsUnmeasuredSamples() throws Exception {
        Path p=dir.resolve("data.tsv"), roster=dir.resolve("subjects.tsv");
        Files.writeString(p,"Sample\tevent\tONCOGENIC\n"+
                "X\t1\tOncogenic\nX\t1\tLikely Oncogenic\nX\t2\tOncogenic\nX\t2\tUnknown\n"+
                "X\t3\tUnknown\nX\t4\tLikely Neutral\nX\t.\tOncogenic\n.\t1\tOncogenic\n");
        Files.writeString(roster,"Sample\nY\nX\n");
        assertEquals(0,run("burden",p,"--sample-column","Sample","--event-keys","event","--sample-roster",roster.toString()));
        var table=Files.readAllLines(dir.resolve("burden/burden.tsv"));
        assertEquals("Y\t0\t0\t0\t0\t0\t0\t0\tNO_INPUT_ROWS",table.get(1));
        assertEquals("X\t7\t4\t1\t1\t1\t1\t1\tOBSERVED",table.get(2));
        assertTrue(Files.readString(dir.resolve("burden/WARNINGS.md")).contains("Rows lacking sample ID: 1"));
        Files.writeString(roster,"Sample\nY\n");
        assertEquals(2,run("outside",p,"--sample-column","Sample","--event-keys","event","--sample-roster",roster.toString()));
        assertFalse(Files.exists(dir.resolve("outside/selected.tsv")));
    }
    @Test void invalidRowsFailAtomicallyAndAbsentExportSkips() throws Exception {
        Path p=dir.resolve("source.tsv");
        Files.writeString(p,"event\tONCOGENIC\nA\tOncogenic\nB\n");
        assertEquals(2,run("bad",p));assertFalse(Files.exists(dir.resolve("bad/selected.tsv")));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("field count"));
        assertEquals(3,run("skip",dir.resolve("absent.tsv")));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("Supply the input TSV"));
    }
}
