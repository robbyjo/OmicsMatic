/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class WashuStatesTest {
    @TempDir Path dir;
    private int command(String op,String... args) {
        var a=new ArrayList<>(List.of("washu",op));a.addAll(List.of(args));
        return JLinAlgCli.run(a.toArray(String[]::new),System.out,System.err);
    }
    Path file(String name,String contents) throws IOException {return Files.writeString(dir.resolve(name),contents);}

    @Test void browserPositionAndBedUseTheSameBaseAndTrackCoverageUsesTheUnion() throws Exception {
        Path bed=file("state.bed","chr7\t99\t100\tLEFT\nchr7\t100\t104\tA\nchr7\t101\t106\tB\nchr7\t103\t103\tEMPTY\nchr7\t106\t107\tRIGHT\n");
        Path loci=file("q.bed","chr7\t100\t106\twindow\nchr7\t101\t102\tvariant\nchr7\t107\t108\tabsent\n");
        Path marker=file("m.bed","chr7\t101\t102\trs1\nchr7\t107\t108\trs2\n");
        Path out=dir.resolve("data");
        assertEquals(0,command("states","--genome","GRCh38","--loci",loci.toString(),"--bed",bed.toString(),"--name","islet",
                "--markers",marker.toString(),"--out",out.toString()));
        var table=Files.readAllLines(out.resolve("states.tsv"));
        assertEquals(5,table.size());assertTrue(table.get(1).contains("\t100\t104\t100\t104\tA\tA\tblue\t"));
        var cov=Files.readAllLines(out.resolve("coverage.tsv"));
        assertEquals("window\tislet\tchr7\t100\t106\t2\t6\t0\t9\t0\t0",cov.get(1));
        assertTrue(cov.get(3).contains("\t0\t0\t1\t0\t"));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no overlapping feature"));
        var markers=Files.readAllLines(out.resolve("markers.tsv"));
        assertEquals(6,markers.size());assertTrue(markers.get(5).contains("rs2\tislet\tchr7\t107\t108\t\t\t\t"));
        Path one=dir.resolve("single");
        assertEquals(0,command("states","--genome","hg38","--region","chr7:102-102","--bed",bed.toString(),"--out",one.toString()));
        assertEquals(WashuRegion.parse("chr7:102-102"),WashuRegion.parse("chr7 101 102"));
        assertEquals(3,Files.readAllLines(one.resolve("states.tsv")).size());
        assertEquals(2,command("states","--genome","hg38","--region","chr7:102-102","--bed",bed.toString(),"--out",one.toString()));
    }

    @Test void localHubKeepsRawStateAndConfiguredNameAndColorAndSafeOfflineText() throws Exception {
        Path bed=dir.resolve("states.bgz");
        try(var g=new GZIPOutputStream(Files.newOutputStream(bed))) {g.write("chr1\t0\t10\t7\n".getBytes(StandardCharsets.UTF_8));}
        Path hub=file("hub.json","""
            [{"type":"categorical","name":"islet","filename":"states.bgz","genome":"GRCh38",
              "options":{"category":{"7":{"name":"Enhancer </script>","color":"#ef0"}}}},
             {"type":"hic","name":"contacts","filename":"unused.hic"}]
            """);
        Path out=dir.resolve("track");
        assertEquals(0,command("states","--genome","hg38","--region","chr1:1-1","--tracks",hub.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("states.tsv")).contains("7\tEnhancer </script>\t#ef0"));
        String html=Files.readString(out.resolve("view.html"));assertFalse(html.contains("Enhancer </script>"));
        assertTrue(html.contains("Enhancer \\u003c/script\\u003e"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("hic"));
        assertEquals(2,command("states","--genome","hg19","--region","chr1:1-1","--tracks",hub.toString(),"--out",dir.resolve("wrong").toString()));
        assertFalse(Files.exists(dir.resolve("wrong/states.tsv")));
    }

    @Test void originalBedSourceSemanticsPreserveUnnamedNegativeAndRepeatedRows() throws Exception {
        file("a.bed","chr1\t0\t10\nchr1\t1\t2\t.\t0\t-\nchr1\t1\t2\t.\t0\t-\n");
        Path hub=file("hub.json","[{\"type\":\"bed\",\"filename\":\"a.bed\",\"name\":\"Annotation\",\"options\":{\"color2\":\"purple\"}}]");
        Path out=dir.resolve("bed");
        assertEquals(0,command("states","--genome","hg19","--region","chr1:2-2","--tracks",hub.toString(),"--out",out.toString()));
        var rows=Files.readAllLines(out.resolve("states.tsv"));
        assertEquals(4,rows.size());assertTrue(rows.get(1).contains("\tchr1:0-10\tchr1:0-10\tblue\t"));
        assertEquals(rows.get(2),rows.get(3));assertTrue(rows.get(2).contains("\t\t\tpurple\t"));
    }

    @Test void missingTrackOrOriginalRuntimeSkipsWithActionAndNoPartialTables() throws Exception {
        Path a=file("a.bed","chr1\t0\t10\t7\n");
        Path hub=file("hub.json","[{\"type\":\"categorical\",\"filename\":\"a.bed\"},{\"type\":\"categorical\",\"filename\":\"missing.bed\"}]");
        Path target=dir.resolve("missing");
        assertEquals(3,command("states","--genome","hg38","--region","chr1:1-1","--tracks",hub.toString(),"--out",target.toString()));
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("missing.bed"));
        assertFalse(Files.exists(target.resolve("states.tsv")));
        assertEquals(3,command("render-original","--genome","hg38","--region","chr1:1-1","--hub",hub.toString(),
            "--runtime-dir",dir.resolve("uninstalled").toString(),"--out",dir.resolve("original").toString()));
        assertTrue(Files.readString(dir.resolve("original/WARNINGS.md")).contains("54.0.4"));
        assertTrue(Files.isRegularFile(a));
    }
}
