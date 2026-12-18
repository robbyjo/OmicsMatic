/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

/** Synthetic support tables for reported human fusion junctions. */
class FusionMapTest {
    @TempDir Path dir;

    private static final String REPORT="FusionDetection.FusionReport.Table.txt";
    private static final String SCORE_HEADER="row\tid\tunique\tseeds\trescued\tsupport\tdistance\tpattern\tcanonical\tsrpkm\tdecision";
    private static final String GROUP_HEADER="group\trows\tseeds\trescued\tsupport\trepresentative\tstatus\tsrpkm";
    private static final String MEMBERS="group\tfusion_id\n";
    private static final String PREFIX="FusionID\ttest.bam.UniqueCuttingPositionCount\ttest.bam.SeedCount"
            +"\ttest.bam.RescuedCount\tStrand\tChromosome1\tPosition1\tChromosome2\tPosition2"
            +"\tKnownGene1\tKnownTranscript1\tKnownExonNumber1\tKnownTranscriptStrand1"
            +"\tKnownGene2\tKnownTranscript2\tKnownExonNumber2\tKnownTranscriptStrand2\tFusionJunctionSequence";
    private static final String LEGACY=PREFIX+"\tSplicePattern\tFusionGene\tFrameShift";
    private static final String MODERN=PREFIX+"\tFusionGene\tSplicePattern\tSplicePatternClass\tFrameShift"
            +"\tFrameShiftClass\tDistance\tOnExonBoundary\tFilter";

    private static String data(String header,String... lines) {
        return header+"\n"+(lines.length==0?"":String.join("\n",lines)+"\n");
    }

    private static String modern(String id,long positions,long seeds,long rescued) {
        return id+"\t"+positions+"\t"+seeds+"\t"+rescued+"\t+-\t1\t10000\t2\t400"
                +"\tA\tt1\t3\t+\tB\tt2\t1\t-\t"+"N".repeat(30)+"@"+"n".repeat(30)
                +"\tA->B\tGT-AG\tCanonicalPattern[Major]\t0->0\tInFrame\t-1\tBoth\t";
    }

    private static String entry(String id) { return modern(id,2,1,1); }

    private static String legacy(String id) {
        return id+"\t2\t1\t1\t--\t1\t10000\t1\t400"
                +"\tuc1.1\tuc1.1\t1\t+\tuc2.2,uc3.3\tuc2.2,uc3.3\t2,3\t++\t"+"N".repeat(30)+"n".repeat(30)
                +"\tGT-AG\tuc2.2,uc3.3->uc1.1\t2->";
    }

    private static String field(String row,int column,String value) {
        String[] fields=row.split("\t",-1);
        fields[column-1]=value;
        return String.join("\t",fields);
    }

    private static String sameChromosome(String id,int pos) {
        String row=field(field(entry(id),8,"1"),9,Integer.toString(pos));
        return field(row,24,Integer.toString(Math.abs(10000-pos)));
    }

    private Path file(String s) throws IOException {
        return Files.writeString(Files.createTempFile(dir,"data-",".tsv"),s);
    }

    private static String text(Path out,String name) throws IOException {
        return Files.readString(out.resolve(name));
    }

    private static List<String[]> contents(Path out,String name) throws IOException {
        return text(out,name).lines().skip(1).map(s->s.split("\t",-1)).toList();
    }

    private Path run(int code,String mode,Path input,String... options) throws IOException {
        Path out=Files.createTempDirectory(dir,"run").resolve("output");
        var args=new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            assertEquals(code,FusionMapCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(marker),log::toString);
            for (String name:List.of(REPORT,"scores.tsv","groups.tsv","comparisons.tsv","summary.tsv"))
                assertFalse(Files.exists(out.resolve(name)),name);
        }
        if (code==2 && !Files.exists(out)) return out; // Argument checks can precede a transaction.
        String status=text(out,"analysis-status.json").replaceAll("\\s+","");
        String warnings=text(out,"WARNINGS.md");
        assertFalse(warnings.isBlank());
        assertTrue(status.contains("\"exit_code\":"+code),status);
        if (code!=0) {
            assertTrue(warnings.contains(code==3?"SKIP3":"FAIL2"),warnings);
            assertTrue(status.contains("\"status\":\""+(code==3?"skipped":"failed")+"\""),status);
        } else if (mode.equals("filter")) {
            assertEquals(SCORE_HEADER,text(out,"scores.tsv").lines().findFirst().orElseThrow());
            boolean empty=text(out,REPORT).lines().count()==1;
            assertTrue(status.contains("\"status\":\""+(empty?"NO_RESULT":"completed")+"\""),status);
            if (empty) assertTrue(warnings.contains("NO_RESULT"),warnings);
        } else if (mode.equals("aggregate")) {
            assertEquals(GROUP_HEADER,text(out,"groups.tsv").lines().findFirst().orElseThrow());
        }
        return out;
    }

    private Path filter(String data,String... args) throws IOException {
        return run(0,"filter",file(data),args);
    }

    @Test void defaultRetainsInputOrderRepeatedGenesAndFlaggedRows() throws IOException {
        String flagged=field(modern("second",4,4,0),26,"InBlackList");
        String raw=data(MODERN,flagged,entry("first"));
        Path out=filter(raw);
        assertEquals(raw,text(out,REPORT));
        assertEquals(data(SCORE_HEADER,
                "1\tsecond\t4\t4\t0\t4\t-1\tGT-AG\ttrue\t\tKEEP",
                "2\tfirst\t2\t1\t1\t2\t-1\tGT-AG\ttrue\t\tKEEP"),text(out,"scores.tsv"));
        assertEquals(data(MODERN,entry("first")),text(filter(raw,"--exclude-flagged"),REPORT));
    }

    @Test void compressedLegacyInputPreservesOpaqueIdentifiersAndColumnOrder() throws IOException {
        String raw=data(LEGACY,legacy("r"));
        var gz=dir.resolve("report.txt.gz");
        try (var zip=new GZIPOutputStream(Files.newOutputStream(gz))) {
            zip.write(raw.replace("\n","\r\n").getBytes(StandardCharsets.UTF_8));
        }
        Path out=run(0,"filter",gz,"--profile","ge2011");
        assertEquals(raw,text(out,REPORT));
        assertEquals(data(SCORE_HEADER,"1\tr\t2\t1\t1\t2\t9600\tGT-AG\ttrue\t\tKEEP"),text(out,"scores.tsv"));
    }

    @Test void publishedSupportCriteriaIncludeStrictDistanceAndEachEvidenceRequirement() throws IOException {
        String close=sameChromosome("boundary",5000), far=sameChromosome("far",4999);
        String inter=entry("trans");
        Path out=filter(data(MODERN,close,far,modern("noSeed",2,0,2),modern("noRescue",2,2,0),
                modern("onePosition",1,1,1),inter),"--profile","ge2011");
        assertEquals(data(MODERN,far,inter),text(out,REPORT));
        var scores=contents(out,"scores.tsv");
        assertEquals(6,scores.size());
        assertEquals(List.of("5000","5001","-1","-1","-1","-1"),scores.stream().map(r->r[6]).toList());
        assertEquals(List.of("far","trans"),scores.stream().filter(r->r[10].equals("KEEP")).map(r->r[1]).toList());
        assertTrue(scores.stream().noneMatch(r->r[10].isBlank()));
    }

    @Test void landUsesAllThreeReportedClassesAndHandlesFlagsIndependently() throws IOException {
        String valid=entry("major");
        String minor=field(field(entry("minor"),20,"GC-AG"),21,"CanonicalPattern[Minor]");
        String flagged=field(entry("flag"),26,"InFamilyList");
        String noncanonical=field(field(entry("other"),20,"TT-CC"),21,"NonCanonicalPattern");
        String raw=data(MODERN,valid,flagged,minor,noncanonical,field(entry("frame"),23,"FrameShift"),
                field(entry("single"),25,"Single"),field(entry("none"),25,"None"));
        Path out=filter(raw,"--profile","land");
        assertEquals(data(MODERN,valid,flagged,minor),text(out,REPORT));
        assertEquals("false",contents(out,"scores.tsv").get(3)[8]);
        assertEquals(data(MODERN,valid,minor),text(filter(raw,"--profile","land","--exclude-flagged"),REPORT));
    }

    @Test void noRowsProducesHeaderOnlyReportAndKeepsAnyRejectionEvidence() throws IOException {
        Path empty=filter(data(MODERN));
        assertEquals(data(MODERN),text(empty,REPORT));
        assertEquals(data(SCORE_HEADER),text(empty,"scores.tsv"));
        Path dropped=filter(data(MODERN,modern("r",2,3,0)),"--profile","ge2011");
        assertEquals(data(MODERN),text(dropped,REPORT));
        assertEquals(1,contents(dropped,"scores.tsv").size());
    }

    @Test void normalizedAbundanceCountsSeedsAndRetainsFractionalPrecision() throws IOException {
        String raw=data(MODERN,entry("one"),modern("many",4,1,99),modern("twice",3,2,1));
        Path out=filter(raw,"--read-length","75","--mismatches","2","--mapped-reads","33000000");
        var rows=contents(out,"scores.tsv");
        assertEquals(3,rows.size());
        for (int i=0;i<3;i++) assertEquals((i==2?2:1)*1e9/(30*33e6),Double.parseDouble(rows.get(i)[9]),1e-9);
        Path shorter=filter(raw,"--read-length","38","--anchor","17","--mismatches","0","--mapped-reads","1000000");
        assertEquals(200,Double.parseDouble(contents(shorter,"scores.tsv").get(0)[9]),1e-9);
    }

    @Test void groupsUseSeedThenRescueRankingWithoutAssigningAnExactTie() throws IOException {
        String raw=data(MODERN,modern("a",2,2,2),modern("b",3,3,1),modern("c",3,1,9),
                modern("d",2,1,1),modern("e",2,1,2),entry("f"),entry("g"));
        var groups=file(MEMBERS+"A\tc\nB\td\nA\ta\nA\tb\nB\te\nC\tg\nC\tf\n");
        var out=run(0,"aggregate",file(raw),"--groups",groups.toString());
        var byGroup=new TreeMap<String,String>();
        for (String[] r:contents(out,"groups.tsv")) assertNull(byGroup.put(r[0],String.join("\t",r)));
        assertEquals(Map.of("A","A\t3\t6\t12\t18\tb\tRESOLVED\t",
                "B","B\t2\t2\t3\t5\te\tRESOLVED\t","C","C\t2\t2\t2\t4\t\tTIE\t"),byGroup);
    }

    @Test void normalizedGroupUsesTotalSeedsAcrossMembers() throws IOException {
        var raw=file(data(LEGACY,legacy("a"),field(legacy("b"),3,"2")));
        var groups=file(MEMBERS+"g\ta\ng\tb\n");
        var out=run(0,"aggregate",raw,"--groups",groups.toString(),"--read-length","75","--mapped-reads",
                "10000000","--mismatches","2");
        var rows=contents(out,"groups.tsv");
        assertEquals(1,rows.size());
        assertEquals("b",rows.get(0)[5]);
        assertEquals(10,Double.parseDouble(rows.get(0)[7]),1e-9);
    }

    @ParameterizedTest
    @ValueSource(strings={"g\ta\n","g\ta\ng\tb\ng\tc\n","g\ta\nh\ta\ng\tb\n","g\ta\ng\ta\ng\tb\n",
            "g\ta\n\tb\n","g\ta\ng\tb\textra\n"})
    void invalidGroupAssignmentsCannotPublishResults(String members) throws IOException {
        var input=file(data(MODERN,entry("a"),entry("b")));
        run(2,"aggregate",input,"--groups",file(MEMBERS+members).toString());
    }

    @ParameterizedTest
    @ValueSource(strings={"5=++","6=3","8=4"})
    void incompatibleGroupMembersFail(String edit) throws IOException {
        String[] parts=edit.split("=");
        String second=field(entry("b"),Integer.parseInt(parts[0]),parts[1]);
        var input=file(data(MODERN,entry("a"),second));
        run(2,"aggregate",input,"--groups",file(MEMBERS+"g\ta\ng\tb\n").toString());
    }

    @ParameterizedTest
    @ValueSource(strings={"1=","1=a","2=3","2=-1","3=1.5","4=-1","4=NaN","5=+x","6=","7=0","8=",
            "9=-1","9=3.0","24=5","3=9223372036854775807"})
    void malformedSecondRecordRejectsWholeInput(String edit) throws IOException {
        String[] parts=edit.split("=",-1);
        String bad=field(entry("b"),Integer.parseInt(parts[0]),parts[1]);
        Path out=run(2,"filter",file(data(MODERN,entry("a"),bad)));
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
    }

    @Test void wrongLayoutAndSampleMismatchFail() throws IOException {
        run(2,"filter",file(data(field(MODERN,3,"other.SeedCount"),entry("a"))));
        run(2,"filter",file(data(field(LEGACY,19,"FusionGene"),legacy("a"))));
        run(2,"filter",file(data(MODERN,legacy("a"))));
        run(2,"filter",file(data(LEGACY,entry("a"))));
    }

    @Test void annotationOptionsRequireModernColumns() throws IOException {
        var input=file(data(LEGACY,legacy("x")));
        run(2,"filter",input,"--profile","land");
        run(2,"filter",input,"--exclude-flagged");
    }

    @ParameterizedTest
    @ValueSource(strings={"--profile invalid","--read-length 75","--mismatches 2","--anchor 17",
            "--read-length 49 --mismatches 2 --mapped-reads 100000",
            "--read-length 75 --mismatches 2 --mapped-reads 0",
            "--read-length 75 --mismatches -1 --mapped-reads 100000",
            "--read-length 75 --mismatches 2 --mapped-reads 100000 --anchor 0"})
    void invalidSettingsAreActionable(String options) throws IOException {
        run(2,"filter",file(data(MODERN,entry("x"))),options.split(" "));
    }

    private static final String INTERVALS="truepositive\tFusionMap\tlocation acceptor gene\tcell.line\tlocation donor gene";

    @Test void compareMatchesInclusiveEndpointsInEitherOrderWithoutUsingReportedLabels() throws IOException {
        var report=file(data(MODERN,entry("r")));
        var ranges=file(data(INTERVALS,
                "A:B\tA:B\tchr2:399-400\tline\tchr1:10000-10020",
                "X:Y\tNA\tchr1:10000-10000\tline\tchr2:400-401",
                "A:C\tNA\tchr2:401-420\tline\tchr1:9900-10001",
                "B:C\tA:B\tchr2:400-400\tline\tchr1:9800-9900"));
        var out=run(0,"compare",report,"--intervals",ranges.toString(),"--add-chr");
        assertEquals(data("row\tcell_line\tpair\tstatus\thits\texpected\tconcordance",
                "1\tline\tA:B\tMATCH\t1\tA:B\tAGREE",
                "2\tline\tX:Y\tMATCH\t1\tNA\tDIFFERENT",
                "3\tline\tA:C\tABSENT\t0\tNA\tAGREE",
                "4\tline\tB:C\tABSENT\t0\tA:B\tUNCHECKED"),text(out,"comparisons.tsv"));
    }

    @Test void unevaluableIntervalsPreserveRowsAndProduceNoResult() throws IOException {
        var report=file(data(LEGACY,legacy("r")));
        var ranges=file(data(INTERVALS,"A:B\tNA\tNA\tline\t1:10000-10020",
                "X:Y\tX:Y\t1:400-401\tline\t","A:C\tNA\t1:401420\tline\t1:9900-10001",
                "B:C\tB:C\t1:410-400\tline\t1:9800-9900"));
        for (var source:List.of(ranges,file(data(INTERVALS)))) {
            var out=run(0,"compare",report,"--intervals",source.toString());
            assertTrue(text(out,"analysis-status.json").contains("NO_RESULT"));
            assertTrue(text(out,"WARNINGS.md").contains("NO_RESULT"));
            var rows=contents(out,"comparisons.tsv");
            if (source.equals(ranges)) {
                assertEquals(List.of("MISSING","MISSING","MALFORMED","MALFORMED"),
                        rows.stream().map(r->r[3]).toList());
                assertTrue(rows.stream().allMatch(r->r[6].equals("UNCHECKED")));
            } else assertTrue(rows.isEmpty());
        }
    }

    @Test void compareRequiresReadableIntervalsAndCompatibleChromosomeNames() throws IOException {
        var report=file(data(MODERN,entry("r")));
        var ranges=file(data(INTERVALS,"A:B\tA:B\tchr2:400-401\tline\tchr1:10000-10020"));
        run(3,"compare",report,"--intervals",dir.resolve("missing.tsv").toString());
        run(2,"compare",report,"--intervals",ranges.toString());
        var prefixed=file(data(MODERN,field(field(entry("r"),6,"chr1"),8,"chr2")));
        run(2,"compare",prefixed,"--intervals",ranges.toString(),"--add-chr");
        run(2,"compare",report,"--intervals",file("truepositive\tFusionMap\nA:B\tNA\n").toString());
    }

    @Test void missingReportOrGroupsAreSkipped() throws IOException {
        run(3,"filter",dir.resolve("absent.txt"));
        run(3,"aggregate",file(data(MODERN,entry("a"))),"--groups",dir.resolve("missing.tsv").toString());
    }
}
