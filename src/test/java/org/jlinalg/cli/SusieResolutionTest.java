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

class SusieResolutionTest {
    @TempDir Path dir;
    private static final String HEADER = "Set trait loci Component CS_SNP PIP maf_loci";
    private static final String FIRST = "WGS 001 1:10:C:T L1 1:11:C:A 0.2 0.1";
    private static final String EMPTY = "WGS 001 1:10:C:T NA NA NA 0.1";

    private Path run(int expected, boolean gzip, String header, String... data) throws IOException {
        Path input = dir.resolve("cred "+UUID.randomUUID()+".tsv"+(gzip ? ".gz":""));
        if (expected!=3) {
            try (OutputStream stream = gzip ? new GZIPOutputStream(Files.newOutputStream(input))
                                            : Files.newOutputStream(input)) {
                stream.write((header+"\n"+String.join("\n",data)+"\n").replace(' ','\t').getBytes(UTF_8));
            }
        }
        Path output = dir.resolve(UUID.randomUUID().toString());
        var log = new ByteArrayOutputStream();
        var args = new String[]{"susie-tools","resolution","--input",input.toString(),
                "--out",output.toString(),"--no-config","--no-log"};
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args,stream,stream),log.toString(UTF_8));
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.isRegularFile(output.resolve("WARNINGS.md")));
        for (String f : List.of("sets","summary","distribution","quantiles"))
            assertEquals(expected==0,Files.exists(output.resolve(f+".tsv")));
        if (expected!=0) assertTrue(log.toString(UTF_8).contains(expected==3 ? "SKIP3" : "FAIL2"));
        return output;
    }

    private List<String> get(Path out,String file,String column) throws IOException {
        var rows = Files.readAllLines(out.resolve(file+".tsv"));
        int k = Arrays.asList(rows.get(0).split("\t")).indexOf(column);
        assertTrue(k>=0,column);
        return rows.stream().skip(1).map(s -> s.split("\t",-1)[k]).toList();
    }

    @Test void compressedAndUnsorted() throws IOException {
        Path out = run(0,true,HEADER,FIRST,"HRC 001 1:10:C:T L1 1:11:C:A 1 .001",
                "WGS 001 1:10:C:T L2 1:11:C:A .1 .1",
                "WGS 001 1:10:C:T L1 1:200011:A:G .8 1e-1",FIRST.replace("001","1"));
        assertEquals(List.of("001","001","001","1"),get(out,"sets","trait"));
        assertEquals(List.of("2","1","1","1"),get(out,"sets","members"));
        assertEquals(List.of("200000","0","0","0"),get(out,"sets","span_bp"));
        assertEquals(List.of("≥100","0","0","0"),get(out,"sets","span_group_kb"));
        assertEquals(List.of("2","1"),get(out,"summary","loci"));
        assertEquals(List.of("3","1"),get(out,"summary","sets"));
        assertEquals(List.of("4","1"),get(out,"summary","members"));
        assertEquals(List.of("Common","Rare"),get(out,"summary","variant_loci"));
    }

    @Test void overlappingMembershipsCountSeparatelyForTypeSeven() throws IOException {
        Path out = run(0,false,HEADER,FIRST,FIRST.replace("L1","L2"),
                "WGS 001 1:10:C:T L1 1:9:T:A 0.8 .1");
        List<String> pip = get(out,"quantiles","pip");
        assertEquals(981,pip.size());
        assertEquals(.2,Double.parseDouble(pip.get(490)),1e-15);
        assertEquals(.5,Double.parseDouble(pip.get(740)),1e-15);
        assertEquals(.788,Double.parseDouble(pip.get(980)),1e-15);
        assertEquals("0.01",get(out,"quantiles","quantile").get(0));
        assertEquals("0.99",get(out,"quantiles","quantile").get(980));
    }

    @Test void noSetIsNotASingleton() throws IOException {
        Path out = run(0,false,HEADER,EMPTY,FIRST.replace("001","002"));
        assertEquals(List.of("NO_CS","OK"),get(out,"sets","status"));
        assertEquals(List.of("0","1"),get(out,"sets","members"));
        assertEquals(List.of("NA","0"),get(out,"sets","span_bp"));
        assertEquals(List.of("1"),get(out,"summary","no_cs"));
        assertEquals(List.of("1"),get(out,"summary","singletons"));
        assertEquals("1.0",get(out,"distribution","fraction").get(0));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_CS"));
    }

    @Test void emptyStratumNoImputation() throws IOException {
        Path out = run(0,false,HEADER,EMPTY);
        assertEquals(List.of("NA"),get(out,"summary","median_pip"));
        assertEquals(Collections.nCopies(11,"NA"),get(out,"distribution","fraction"));
        assertTrue(get(out,"quantiles","pip").isEmpty());
    }

    @Test void coLocatedAllelesHaveZeroSpan() throws IOException {
        Path out = run(0,false,HEADER,FIRST,FIRST.replace("11:C:A","11:C:G"));
        assertEquals(List.of("1"),get(out,"summary","multiple_at_same_position"));
        assertEquals(List.of("0"),get(out,"summary","singletons"));
        assertEquals(List.of("0"),get(out,"sets","span_bp"));
    }

    @Test void boundaryIsExplicit() throws IOException {
        Path out = run(0,false,HEADER+" variant_loci",FIRST.replace("0.1","0.01")+" Boundary");
        assertEquals(List.of("Boundary"),get(out,"summary","variant_loci"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Boundary"));
        run(2,false,HEADER+" variant_loci",FIRST+" Rare");
        Path near = run(0,false,HEADER,FIRST.replace("0.1","0.0100000000000000001"));
        assertEquals(List.of("Common"),get(near,"summary","variant_loci"));
    }

    @Test void binEdges() {
        int[] n = {1,2,3,5,6,10,11,50,51};
        assertArrayEquals(new int[]{0,1,2,2,3,3,4,4,5},Arrays.stream(n).map(ResolutionTable::sizeBin).toArray());
        int[] bp = {0,1,999,1000,9999,10000,99999,100000};
        assertArrayEquals(new int[]{0,1,1,2,2,3,3,4},Arrays.stream(bp).map(ResolutionTable::spanBin).toArray());
    }

    @Test void rejectDuplicateMembersAndConflictingLeads() throws IOException {
        run(2,false,HEADER,FIRST,FIRST);
        run(2,false,HEADER,EMPTY,EMPTY);
        run(2,false,HEADER,FIRST,EMPTY);
        run(2,false,HEADER,EMPTY,FIRST);
        run(2,false,HEADER,FIRST,FIRST.replace("L1","L2").replace("0.1","0.2"));
    }

    @Test void malformedAndOutOfRange() throws IOException {
        for (String p : List.of("NA","1.1","NaN","-0.01","1e-900","Infinity","0x1.0p0"))
            run(2,false,HEADER,FIRST.replace("0.2",p));
        run(2,false,HEADER,FIRST.replace("0.1","0.51"));
        run(2,false,HEADER,FIRST.replace("1:11","2:11"));
        run(2,false,HEADER,FIRST.replace("1:11","1:0"));
        run(2,false,HEADER,FIRST.replace("L1","NA"));
        run(2,false,HEADER.replace("trait","loci"),FIRST);
        run(2,false,HEADER);
    }

    @Test void missingInputIsSkipped() throws IOException {
        run(3,false,HEADER);
    }
}
