/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class FusionReportsCliTest {
    @TempDir Path dir;
    private static final String LISTS = "event\ttools\n";
    private static final String FILES = "caller\tfile\n";
    private static final String FM = "KnownGene1\tKnownGene2\tcount\n";
    private static final String JAFFA = "fusion genes,spanning pairs,spanning reads\n";

    private Path call(String op,String input,int expected,String... flags) throws Exception {
        var source = dir.resolve("input.tsv");
        var target = Files.createTempDirectory(dir,"test").resolve("result");
        if (input != null) Files.writeString(source,input);
        var args = new ArrayList<>(List.of(op,"--input",source.toString(),"--out",target.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var out = new PrintStream(log)) {
            int code = FusionReportsCli.run(args.toArray(String[]::new),out,out);
            assertEquals(expected,code,log::toString);
        }
        String warnings = Files.readString(target.resolve("WARNINGS.md"));
        String marker = switch (expected) {
            case 2 -> "FAIL2";
            case 3 -> "SKIP3";
            default -> "WARNING";
        };
        assertTrue(log.toString().contains(marker),log::toString);
        assertTrue(warnings.contains(marker),warnings);
        assertTrue(Files.readString(target.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected != 0) {
            try (var files = Files.list(target)) {
                assertTrue(files.noneMatch(f -> f.toString().endsWith(".tsv")));
            }
        }
        return target;
    }

    @Test void countPhysicalBoundariesAndVotes() throws Exception {
        Path out = call("published",LISTS+"a\tstarFusion, fusionCatcher\n\tmapSplice,starFusion,\n"
                + "b\tCICERO\nc\tarriba, jaffa, CICERO, fusionMap\n",0);
        assertEquals(List.of("event\tlines\tobservations\tcallers\tat_least_three",
                "a\t2\t4\t3\ttrue","b\t1\t1\t1\tfalse","c\t1\t4\t4\ttrue"),
                Files.readAllLines(out.resolve("events.tsv")));
        assertTrue(Files.readAllLines(out.resolve("members.tsv")).contains("a\tSTAR-Fusion\t2"));
        var counts = Files.readAllLines(out.resolve("callers.tsv"));
        assertEquals(8,counts.size());
        assertTrue(counts.contains("CICERO\t2\t1\t0\t2"));
        assertTrue(counts.contains("STAR-Fusion\t1\t0\t1\t1"));
        var pairs = Files.readAllLines(out.resolve("pairs.tsv"));
        assertEquals(22,pairs.size());
        assertTrue(pairs.contains("CICERO\tJAFFA\t1\t2"));
        assertTrue(pairs.contains("Arriba\tMapSplice\t0\t2"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 repeated"));
    }

    @Test void zeroCountsAreExplicit() throws Exception {
        Path out = call("published",LISTS+"a\tArriba",0);
        assertTrue(Files.readAllLines(out.resolve("pairs.tsv")).contains("FusionMap\tJAFFA\t0\t0"));
        assertTrue(Files.readAllLines(out.resolve("callers.tsv")).contains("MapSplice\t0\t0\t0\t0"));
    }

    @ParameterizedTest @ValueSource(strings={"","\tArriba","e\t","e\tJAFFA\ne\tArriba",
            "e\tJAFFA,,Arriba","e\tArriba,,","e\t,JAFFA","e\tunknown","e\tJAFFA\n\tCicero",
            "e\tJAFFA\nother","e\tCICERO\textra"})
    void invalidPublished(String s) throws Exception { call("published",LISTS+s,2); }

    @ParameterizedTest @ValueSource(strings={"published","combine"})
    void missingInput(String op) throws Exception { call(op,null,3); }

    @Test void ranksBeforeDedupAndStableTies() throws Exception {
        Files.writeString(dir.resolve("a.tsv"),FM+"X\tY\t1\nB\tA\t9\nA\tB\t7\nC\tD\t7\n");
        Files.writeString(dir.resolve("j.csv"),JAFFA+"B:A,1,0\nC:D,2,3\nY:X,50,50\n");
        Files.writeString(dir.resolve("s.tsv"),"#FusionName\tJunctionReadCount\nA--B\t2\n");
        Path result = call("combine",FILES+"JAFFA\tj.csv\nfusionMap\ta.tsv\nstarFusion\ts.tsv",0);
        var ranks = Files.readAllLines(result.resolve("ranks.tsv"));
        assertEquals(9,ranks.size());
        assertTrue(ranks.contains("FusionMap\t3\tA\tB\t7\t2\t4\tfalse"));
        assertTrue(ranks.contains("FusionMap\t4\tC\tD\t7\t3\t4\ttrue"));
        assertTrue(ranks.contains("JAFFA\t3\tY\tX\t100\t3\t3\ttrue"));
        assertEquals(List.of("first\tsecond\tcallers\tmean_rank\toverlap\tat_least_three",
                "A\tB\t3\t1.0\ttrue\ttrue","C\tD\t2\t2.5\ttrue\tfalse","X\tY\t2\t3.5\ttrue\tfalse"),
                Files.readAllLines(result.resolve("consensus.tsv")));
        var evidence = Files.readAllLines(result.resolve("evidence.tsv"));
        assertEquals(8,evidence.size());
        assertEquals("A\tB\tSTAR-Fusion\t1\t1\t1\t2",evidence.get(1));
        assertEquals("A\tB\tJAFFA\t1\t1\t3\t1",evidence.get(2));
        assertTrue(Files.readString(result.resolve("manifest.yaml")).contains("report_sha256"));
    }

    private static String ciceroRow(String a,String b,int readsA,int readsB) {
        String[] row = new String[55];
        Arrays.fill(row,"");
        row[0] = "sample1";
        row[1] = a;
        row[6] = b;
        row[12] = Integer.toString(readsA);
        row[13] = Integer.toString(readsB);
        return String.join("\t",row)+"\n";
    }

    @Test void unresolvedCiceroRowsKeepSupportRanksButCannotVoteThroughAliases() throws Exception {
        Files.writeString(dir.resolve("final_fusions.txt"),String.join("\t",CiceroTables.FINAL)+"\n"
                +ciceroRow("Old","B",3,2)+ciceroRow("NA","B",4,6)+ciceroRow("B","NA",2,5));
        Files.writeString(dir.resolve("map.tsv"),FM+"B\tA\t7\n");
        var map = Files.writeString(dir.resolve("aliases.tsv"),"alias\tsymbol\nNA\tA\nOld\tA\n");
        Path p = call("combine",FILES+"CICERO\tfinal_fusions.txt\nFusionMap\tmap.tsv\n",0,"--aliases",map.toString());
        assertEquals(List.of("caller\trow\tfirst\tsecond\tsupport\trank\ttotal\tretained",
                "CICERO\t2\tNA\tB\t10\t1\t3\tfalse","CICERO\t3\tB\tNA\t7\t2\t3\tfalse",
                "CICERO\t1\tOld\tB\t5\t3\t3\ttrue","FusionMap\t1\tB\tA\t7\t1\t1\ttrue"),
                Files.readAllLines(p.resolve("ranks.tsv")));
        assertEquals(List.of("first\tsecond\tcaller\trow\trank\ttotal\tsupport",
                "A\tB\tFusionMap\t1\t1\t1\t7","A\tB\tCICERO\t1\t3\t3\t5"),
                Files.readAllLines(p.resolve("evidence.tsv")));
        assertEquals(List.of("first\tsecond\tcallers\tmean_rank\toverlap\tat_least_three",
                "A\tB\t2\t2.0\ttrue\tfalse"),Files.readAllLines(p.resolve("consensus.tsv")));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("2 CICERO rows with unresolved partners"));
    }

    @Test void ciceroFinalMalformedHeaderFailsWithoutPartialVotes() throws Exception {
        Files.writeString(dir.resolve("map.tsv"),FM+"B\tA\t7\n");
        Files.writeString(dir.resolve("bad.tsv"),String.join("\t",CiceroTables.FINAL)
                .replace("sv_frame_index","unexpected")+"\n"+ciceroRow("A","B",3,2));
        call("combine",FILES+"FusionMap\tmap.tsv\nCICERO\tbad.tsv\n",2);
    }

    @Test void explicitAliasesPreserveRawEvidence() throws Exception {
        Files.writeString(dir.resolve("a.tsv"),FM+"B\tOld\t4\nA\tB\t2\nb\tA\t0\n");
        var map = Files.writeString(dir.resolve("aliases.tsv"),"alias\tsymbol\nOld\tA\n");
        Path p = call("combine",FILES+"FusionMap\ta.tsv",0,"--aliases",map.toString());
        assertTrue(Files.readAllLines(p.resolve("ranks.tsv")).contains("FusionMap\t1\tB\tOld\t4\t1\t3\ttrue"));
        assertEquals(List.of("first\tsecond\tcallers\tmean_rank\toverlap\tat_least_three",
                "A\tB\t1\t1.0\tfalse\tfalse","A\tb\t1\t3.0\tfalse\tfalse"),
                Files.readAllLines(p.resolve("consensus.tsv")));
    }

    @Test void headerOnlyIsDistinctFromMissing() throws Exception {
        Files.writeString(dir.resolve("empty.csv"),JAFFA);
        Path p = call("combine",FILES+"JAFFA\tempty.csv",0);
        assertEquals(1,Files.readAllLines(p.resolve("consensus.tsv")).size());
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("no observations"));
    }

    @Test void partialRunSkipsWithoutNumericalOutput() throws Exception {
        Files.writeString(dir.resolve("a.tsv"),FM+"X\tY\t4\n");
        call("combine",FILES+"FusionMap\ta.tsv\nJAFFA\tmissing.csv",3);
    }

    @ParameterizedTest @ValueSource(strings={"","Y\tZ\nZ\tY","Y\tZ\nZ\tA","Y\tZ\nY\tZ","Y\t","Y\tZ\tA",
            "Y\tNA","Y\tN/A","Y\t.","Y\t-"})
    void invalidAliases(String s) throws Exception {
        Files.writeString(dir.resolve("j.csv"),JAFFA+"X:Y,1,2\n");
        var map = Files.writeString(dir.resolve("aliases.tsv"),"alias\tsymbol\n"+s);
        call("combine",FILES+"JAFFA\tj.csv",2,"--aliases",map.toString());
    }

    @ParameterizedTest @ValueSource(strings={"","other\tj.csv","JAFFA\tj.csv\njaffa\tj.csv",
            "JAFFA\tj.csv\nFusionMap\tj.csv","JAFFA\t","JAFFA\tj.csv\nFusionMap\tbad.tsv"})
    void invalidReports(String s) throws Exception {
        Files.writeString(dir.resolve("j.csv"),JAFFA+"X:Y,1,2\n");
        Files.writeString(dir.resolve("bad.tsv"),FM+"Y\tX\t-1\n");
        call("combine",FILES+s,2);
    }
}
