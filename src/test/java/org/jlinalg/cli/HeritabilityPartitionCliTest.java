/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HeritabilityPartitionCliTest {
    @TempDir Path dir;
    private static final String HEADER = "id\tmaf\tld_score\tin_wes\tconsequence\n";

    private Path file(String name, String contents) throws Exception {
        return Files.writeString(dir.resolve(name),contents);
    }

    private Path run(int code,String operation,String name,Path input,String... more) throws Exception {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of(operation,"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(more));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            int actual = HeritabilityPartitionCli.run(args.toArray(String[]::new),log,log);
            assertEquals(code,actual,bytes::toString);
        }
        if (code!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(out.resolve("enrichment.tsv")));
            assertFalse(Files.exists(out.resolve("assignments.tsv")));
        }
        return out;
    }

    @Test void binsBeforeAnnotationsAndBreaksTiesById() throws Exception {
        var input = file("input",HEADER
                + "x\t0.0001\t1\t0\tNA\n"
                + "b\t0.0002\t2\t1\tmissense_variant\n"
                + "a\t0.0002\t2\t0\tNA\n"
                + "c\t0.001\t3\t1\tintron_variant\n"
                + "d\t0.01\t3\t1\tframeshift_variant\n"
                + "e\t0.1\t4\t1\tsynonymous_variant\n"
                + "f\t0.5\t8\t1\tsplice_region_variant\n");
        var result = run(0,"classify","out",input);
        var rows = Files.readAllLines(result.resolve("assignments.tsv"));
        assertEquals(7,rows.size());
        assertTrue(rows.get(1).contains("M1_Low_Outside"));
        assertTrue(rows.get(2).contains("M1_High_Coding"));
        assertTrue(rows.get(3).contains("M2_Low_NonCoding"));
        assertTrue(rows.get(4).contains("M3_Low_Coding"));
        assertTrue(rows.get(5).contains("M4_Low_Coding"));
        assertTrue(rows.get(6).contains("M4_High_NonCoding"));
        assertEquals(25,Files.readAllLines(result.resolve("counts.tsv")).size());
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("ties"));
    }

    @Test void joinsNirvanaVidsAndOverlappingBedIntervals() throws Exception {
        var bed = file("regions.bed","chr2\t10\t20\nchr2\t14\t15\n");
        var input = file("points","id\tmaf\tld_bin\tchr\tposition\n"
                + "a\t0.01\tLow\tchr2\t10\nb\t0.01\tHigh\tchr2\t20\nc\t0.02\tHigh\tchr2\t21\n");
        var json = file("variants.json","""
                {"positions":[{"variants":[{"vid":"b","transcripts":[
                {"consequence":["missense_variant"]},{"consequence":["intron_variant"]}]}]}]}
                """);
        String[] options = {"--targets",bed.toString(),"--ld","supplied","--nirvana",json.toString()};
        run(2,"classify","ambiguous",input,options);
        var output = run(0,"classify","resolve",input,"--targets",bed.toString(),"--ld","supplied",
                "--nirvana",json.toString(),"--mixed","coding");
        var rows = Files.readAllLines(output.resolve("assignments.tsv"));
        assertTrue(rows.get(1).contains("Outside"));
        assertTrue(rows.get(2).contains("M3_High_Coding"));
        assertTrue(rows.get(3).contains("Outside"));
        run(3,"classify","missingVid",input,"--targets",bed.toString(),"--ld","supplied",
                "--nirvana",json.toString(),"--flank","1");
    }

    private Path counts() throws Exception {
        var table = new StringBuilder("component\tn\n");
        for (int i=1;i<=4;i++) for (String ld:List.of("Low","High"))
            for (String group:List.of("Coding","NonCoding","Outside"))
                table.append("M").append(i).append("_").append(ld).append("_").append(group).append("\t1\n");
        return file("counts",table.toString());
    }

    @Test void computesSharesAndRetainsUnconstrainedValues() throws Exception {
        var input = file("share","trait\tscope\tgroup\tshare\tse_share\nA\tRare\tCoding\t0.5\t0.1\n"
                + "B\tCommon\tNonCoding\t-0.1\t0\n");
        var out = run(0,"enrich","result",input,"--counts",counts().toString(),"--mode","shares");
        var fields = Files.readAllLines(out.resolve("enrichment.tsv")).get(1).split("\t");
        assertEquals(1.5,Double.parseDouble(fields[7]));
        assertEquals(0.3,Double.parseDouble(fields[8]),1e-12);
        assertEquals(0.0955807045456294,Double.parseDouble(fields[9]),1e-12);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("outside"));
    }

    @Test void rejectsUnsupportedOrIncompleteInputs() throws Exception {
        run(3,"classify","missing",dir.resolve("not-there"));
        run(2,"classify","unknown",file("unknown.tsv",HEADER+"x\t0.2\t1\t1\tunknown_variant\n"));
        run(2,"classify","duplicate",file("repeat.tsv",HEADER+"x\t0.2\t1\t0\tNA\nx\t0.3\t2\t1\tmissense\n"));
        run(2,"enrich","incomplete",file("bad.tsv","component\tvariance\nM1_Low_Coding\t0.5\n"),
                "--counts",counts().toString());
    }
}
