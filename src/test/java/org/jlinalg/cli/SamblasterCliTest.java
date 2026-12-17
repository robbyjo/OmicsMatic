/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class SamblasterCliTest {
    private static final String HD = "@HD\tVN:1.6\tSO:unsorted\tGO:query\n";
    private static final String LARGE = HD + "@SQ\tSN:A\tLN:249250621\n@SQ\tSN:B\tLN:10000\n";
    private static final String SMALL = HD + "@SQ\tSN:A\tLN:10000\n";
    @TempDir Path dir;

    // Only coordinates and flags are supplied. Both SEQ and QUAL are always absent.
    private static String row(String id, int flag, String ref, int pos, String cigar) {
        return id+"\t"+flag+"\t"+ref+"\t"+pos+"\t"+((flag & 4)==0 ? 20 : 0)+"\t"+cigar+"\t*\t0\t0\t*\t*\n";
    }

    private static String end(String id, int flag, int pos, String cigar, int mate) {
        return id+"\t"+flag+"\tA\t"+pos+"\t20\t"+cigar+"\t=\t"+mate+"\t0\t*\t*\n";
    }

    private static String pair(String id, int left, String a, int right, String b) {
        return end(id,99,left,a,right)+end(id,147,right,b,left);
    }

    private static String pair(String id) { return pair(id,100,"10M",200,"10M"); }

    private static String marked(String block) {
        var result=new StringBuilder();
        for (String line : block.lines().toList()) {
            String[] fields=line.split("\t",-1);
            fields[1]=Integer.toString(Integer.parseInt(fields[1]) | 0x400);
            result.append(String.join("\t",fields)).append('\n');
        }
        return result.toString();
    }

    private Path run(int expected, String operation, String data, String... options) throws IOException {
        Path input=dir.resolve("grouped input.sam"), out=dir.resolve("new result");
        if (data!=null) Files.writeString(input,data);
        var args=new ArrayList<>(List.of(operation,"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int code=SamblasterCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,code,() -> log.toString(StandardCharsets.UTF_8));
        }
        if (data!=null) assertEquals(data,Files.readString(input));
        String notices=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        if (expected!=0) {
            assertTrue(notices.contains(expected==3 ? "SKIP3" : "FAIL2"),notices);
            assertFalse(Files.exists(out.resolve("alignments.sam")));
        }
        return out;
    }

    private Path success(String operation, String header, String data, String expected, String... options)
            throws IOException {
        Path out=run(0,operation,header+data,options);
        String json=Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(json.contains("\"status\":\""+(expected.isEmpty() ? "NO_RESULT" : "completed")+"\""),json);
        var original=header.lines().toList();
        var result=Files.readAllLines(out.resolve("alignments.sam"));
        assertTrue(result.size()>original.size());
        assertEquals(original,result.subList(0,original.size()));
        assertTrue(result.get(original.size()).startsWith("@PG\t"));
        assertEquals(expected.lines().toList(),result.subList(original.size()+1,result.size()));
        return out;
    }

    @ParameterizedTest
    @ValueSource(strings={"mark","remove"})
    void firstSeenWinsAcrossInterveningPairsRegardlessOfTagsMappingQualityOrReadGroup(String operation)
            throws IOException {
        String header=LARGE+"@RG\tID:r1\tSM:test\n@RG\tID:r2\tSM:test\n@PG\tID:previous\n";
        String first=pair("z").replace("\t20\t","\t0\t").replace("\n","\tRG:Z:r1\n");
        String other=pair("b",101,"10M",200,"10M");
        String again=pair("a").replace("\t20\t","\t60\t").replace("\n","\tRG:Z:r2\tNM:i:0\n");
        success(operation,header,first+other+again,first+other+(operation.equals("mark") ? marked(again) : ""));
    }

    @Test void normalizesMateOrderWhilePreservingInputOrder() throws IOException {
        String original=end("a",147,200,"10M",100)+end("a",99,100,"10M",200);
        String reversed=end("b",83,200,"10M",100)+end("b",163,100,"10M",200);
        success("mark",LARGE,original+reversed,original+marked(reversed));
    }

    @Test void tiedPositionsAreOrderedByStrandBeforeCheckingForRepeats() throws IOException {
        String original=pair("a",100,"10M",91,"10M");
        String swapped=end("b",83,91,"10M",100)+end("b",163,100,"10M",91);
        success("remove",LARGE,original+swapped,original);
    }

    @Test void tiedCoordinateCrossReferencePairsPreserveReferenceIdentity() throws IOException {
        String ab=row("x",65,"A",100,"10M")+row("x",129,"B",100,"10M");
        String ba=row("y",65,"B",100,"10M")+row("y",129,"A",100,"10M");
        String aa=row("z",65,"A",100,"10M")+row("z",129,"A",100,"10M");
        success("mark",LARGE,ab+ba+aa,ab+marked(ba)+aa);
    }

    @Test void referenceSpanIncludesDeletionSkipEqualsAndMismatchButNotInsertion() throws IOException {
        // Forward 105-5=100. Reverse 190+16+4-1=209.
        String duplicate=pair("b",105,"2H3S5M",190,"4M2I3M2D4N2=1X1S3H");
        String other=pair("c",105,"2H3S5M",191,"4M2I3M2D4N2=1X1S3H");
        success("mark",LARGE,pair("a")+duplicate+other,pair("a")+marked(duplicate)+other);
    }

    @Test void oppositeEndClipsDoNotChangeTheSignature() throws IOException {
        String duplicate=pair("c",100,"10M8S3H",200,"4H6S10M");
        success("remove",LARGE,pair("a")+duplicate,pair("a"),"--max-read-length","500");
    }

    @Test void negativeUnclippedStartsRemainDistinct() throws IOException {
        String x=pair("x",2,"3H2S5M",200,"10M");
        String y=pair("y",3,"6S5M",200,"10M");
        String z=pair("z",2,"4S5M",200,"10M");
        success("remove",LARGE,x+y+z,x+z);
    }

    private static String reverseLeft(String id) {
        return end(id,113,91,"10M",200)+end(id,177,200,"10M",91);
    }

    @Test void bothEndpointStrandsMatterInAnOrdinaryFirstBin() throws IOException {
        String altRight=end("c",65,100,"10M",209)+end("c",129,209,"10M",100);
        String all=pair("a")+reverseLeft("b")+altRight;
        success("remove",LARGE,all,all);
    }

    @Test void release025CollapsesFirstStrandWhenHeaderIsSmallerThanOneBin() throws IOException {
        String altRight=end("c",65,100,"10M",209)+end("c",129,209,"10M",100);
        Path out=success("mark",SMALL,pair("a")+reverseLeft("b")+altRight,
                pair("a")+marked(reverseLeft("b"))+altRight);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(java.util.Locale.ROOT)
                .contains("small reference"));
    }

    @Test void discordanceDoesNotSeparateOtherwiseIdenticalPairs() throws IOException {
        String discordant=end("b",97,100,"10M",200)+end("b",145,200,"10M",100);
        success("mark",LARGE,pair("a")+discordant,pair("a")+marked(discordant));
    }

    @ParameterizedTest
    @ValueSource(strings={"mark","remove"})
    void secondaryAndSupplementaryEntriesInheritThePrimaryDecision(String operation) throws IOException {
        String original=pair("a")+end("a",355,350,"10M",200);
        String repeat=end("b",2195,490,"10M",100)+pair("b")+end("b",355,450,"10M",200);
        String third=end("c",355,100,"10M",200)+pair("c",350,"10M",200,"10M");
        success(operation,LARGE,original+repeat+third,
                original+(operation.equals("mark") ? marked(repeat) : "")+third);
    }

    @ParameterizedTest
    @ValueSource(strings={"mark","remove"})
    void orphansUseTheMappedSidesLeftCoordinateAcrossStrandsAndRetainTheWholeDecision(String operation)
            throws IOException {
        String first=row("x",73,"A",100,"10M")+row("x",133,"*",0,"*");
        String again=row("y",101,"*",0,"*")+row("y",153,"A",105,"2H3S10M");
        String different=row("z",153,"A",91,"10M")+row("z",101,"*",0,"*");
        success(operation,LARGE,first+again+different,
                first+(operation.equals("mark") ? marked(again) : "")+different);
    }

    @Test void declaredMissingMateAndMappedSingletonUseTheSameOrphanSignature() throws IOException {
        String single=row("s",0,"A",100,"10M");
        String loneFirst=row("f",73,"A",100,"10M");
        String loneSecond=row("l",153,"A",104,"4S8M");
        String other=row("o",16,"B",100,"10M");
        success("remove",LARGE,single+loneFirst+loneSecond+other+pair("a"),single+other+pair("a"));
    }

    @Test void bothUnmappedNeverReserveASignature() throws IOException {
        String a=row("a",77,"*",0,"*")+row("a",141,"*",0,"*");
        String b=row("b",141,"*",0,"*")+row("b",77,"*",0,"*");
        success("remove",LARGE,a+b,a+b);
    }

    @Test void markingDoesNotClearExistingBitsOrRejectTheFirstPremarkedPairAsAKey() throws IOException {
        String first=marked(pair("premarked"));
        success("mark",LARGE,first+pair("later"),first+marked(pair("later")));
    }

    @Test void removalChecksPreexistingFlagsPerLine() throws IOException {
        String mate=end("a",147,200,"10M",100);
        String data=marked(end("a",99,100,"10M",200))+mate+pair("b");
        success("remove",LARGE,data,mate);
    }

    @Test void acceptingMarksSkipsFreshDetectionButRemovesEachMarkedLine() throws IOException {
        String loneMate=end("a",147,200,"10M",100);
        String mixed=marked(end("a",99,100,"10M",200))+loneMate;
        success("remove",LARGE,mixed+pair("b")+pair("c"),loneMate+pair("b")+pair("c"),
                "--accept-dup-marks","yes");
    }

    @Test void acceptingMarksLeavesExistingRowsUnchangedInMarkMode() throws IOException {
        String data=pair("x")+pair("y")+marked(pair("z"));
        success("mark",LARGE,data,data,"--accept-dup-marks","yes");
    }

    @Test void removalOfEveryRecordProducesAHeaderAndNoResult() throws IOException {
        success("remove",LARGE,marked(pair("x")),"");
    }

    @ParameterizedTest
    @ValueSource(strings={"mark","remove"})
    void headerOnlyIsAnExplicitNoResult(String operation) throws IOException {
        success(operation,LARGE,"","");
    }

    private static String incomplete(int flag) {
        return (flag & 4)!=0 ? row("partial",flag,"*",0,"*") : row("partial",flag,"A",100,"10M");
    }

    @ParameterizedTest
    @ValueSource(ints={99,147,4,77,141,355,2195})
    void missingPrimaryOrExpectedMappedMateFailsWithoutPublishingPriorRows(int flag) throws IOException {
        run(2,"mark",LARGE+pair("ok")+incomplete(flag),"--ignore-unmated","no");
    }

    @ParameterizedTest
    @ValueSource(ints={99,147,4,77,141,355,2195})
    void ignoringUnmatedPassesThroughWithoutReservingAKey(int flag) throws IOException {
        String valid=row("singleton",0,"A",100,"10M");
        String data=incomplete(flag)+valid+pair("after");
        success("remove",LARGE,data,data,"--ignore-unmated","yes");
    }

    @ParameterizedTest
    @ValueSource(ints={99,147,0})
    void rejectsRepeatedPrimarySlotsAndMixedPairing(int flag) throws IOException {
        run(2,"remove",LARGE+pair("ok")+pair("broken")+row("broken",flag,"A",120,"10M"));
    }

    @Test void rejectsNoncontiguousReadIdsEvenWhenBothBlocksContainCompletePairs() throws IOException {
        run(2,"remove",LARGE+pair("old")+pair("new")+pair("old",400,"10M",500,"10M"));
    }

    @Test void rejectsUnknownMappedReference() throws IOException {
        run(2,"mark",LARGE+pair("ok")+row("bad",0,"C",20,"10M"));
    }

    @Test void requiresASequenceDictionary() throws IOException {
        run(2,"mark",HD+pair("a"));
    }

    @Test void rejectsTruncatedRowsEvenAfterAValidBlock() throws IOException {
        run(2,"remove",LARGE+pair("a")+"broken\t99\tA\t30\t20\t10M\n");
    }

    @Test void unavailableInputIsSkipped() throws IOException {
        run(3,"remove",null);
    }
}
