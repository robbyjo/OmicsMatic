/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

/** Synthetic report arithmetic for the CICERO 0.3.0 ranking step. */
class CiceroFusionTest {
    @TempDir Path dir;
    private static final String HEADER=String.join("\t",
            "sample","geneA","chrA","posA","ortA","featureA","geneB","chrB","posB","ortB","featureB",
            "sv_ort","readsA","readsB","matchA","matchB","repeatA","repeatB","coverageA","coverageB",
            "ratioA","ratioB","qposA","qposB","total_readsA","total_readsB","contig","type",
            "sv_inframe","sv_posB_adjusted");

    // Different ordinals have distinct breakpoints unless explicitly overridden.
    private static String event(int n,String... changes) {
        String[] fields={"test","A"+n,"1",Integer.toString(n*1000),"+","coding","B"+n,"2",
                Integer.toString(n*2000),"+","coding","?","3","3","50","50","0","0","90","110",
                "0.01","0.01","50","51","300","300",".","CTX","",""};
        List<String> names=Arrays.asList(HEADER.split("\t"));
        assertEquals(names.size(),fields.length);
        for (int i=0;i<changes.length;i+=2) fields[names.indexOf(changes[i])]=changes[i+1];
        return String.join("\t",fields);
    }

    private Path invoke(String table,String pairs,String itds,int code,String... options) throws IOException {
        Path out=dir.resolve("out");
        Path input=dir.resolve("frame.tsv");
        if (table!=null) Files.writeString(input,table);
        var args=new ArrayList<>(List.of("rank","--input",input.toString(),
                "--known-fusions",Files.writeString(dir.resolve("pairs.tsv"),pairs).toString(),
                "--known-itds",Files.writeString(dir.resolve("itds.tsv"),itds).toString(),
                "--read-length","100","--out",out.toString()));
        args.addAll(List.of(options));
        assertEquals(code,CiceroFusionCli.run(args.toArray(String[]::new)));
        if (code==0) {
            assertTrue(Files.isRegularFile(out.resolve("final_fusions.txt")));
            assertTrue(Files.isRegularFile(out.resolve("decisions.tsv")));
        } else {
            assertFalse(Files.exists(out.resolve("final_fusions.txt")));
            assertFalse(Files.exists(out.resolve("decisions.tsv")));
            if (Files.exists(out.resolve("WARNINGS.md")))
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
        }
        return out;
    }

    private static String table(String... rows) {
        return HEADER+"\n"+String.join("\n",rows)+"\n";
    }

    private List<Map<String,String>> rank(String... events) throws IOException {
        return rows(invoke(table(events),"","",0),"decisions.tsv");
    }

    private static List<Map<String,String>> rows(Path out,String file) throws IOException {
        List<String> lines=Files.readAllLines(out.resolve(file));
        String[] names=lines.get(0).split("\t",-1);
        List<Map<String,String>> result=new ArrayList<>();
        for (int i=1;i<lines.size();i++) {
            String[] values=lines.get(i).split("\t",-1);
            assertEquals(names.length,values.length);
            Map<String,String> row=new HashMap<>();
            for (int j=0;j<names.length;j++) assertNull(row.put(names[j],values[j]));
            result.add(row);
        }
        return result;
    }

    private static void score(Map<String,String> event,double expected) {
        assertEquals(expected,Double.parseDouble(event.get("score")),1e-9);
    }

    private static List<String> column(List<Map<String,String>> events,String column) {
        return events.stream().map(e->e.get(column)).toList();
    }

    @Test void weightsUseOppositeMatchesAndRepeatsButOwnRatios() throws IOException {
        // A contributes 80 * .75 * exp(2) * exp(-1); B contributes 20 * .5.
        // Orientation and frame each double their mean.
        Path out=invoke(table(event(1,"sv_ort",">","sv_inframe","0,2","ratioA","0.005","ratioB","0.4",
                "matchB","48","repeatA","0.5","repeatB","0.25","coverageA","80","coverageB","20")),"","",0);
        score(rows(out,"decisions.tsv").get(0),120*Math.E+20);
        var hit=rows(out,"final_fusions.txt").get(0);
        assertEquals("346.19",hit.get("score"));
        assertEquals("0.005",hit.get("ratioA"));
        assertEquals("0.400",hit.get("ratioB"));
        assertEquals("0.250",hit.get("repeatB"));
        assertEquals("upTSS",hit.get("functional effect"));
        assertEquals("0,2",hit.get("frame"));
    }

    @Test void zeroRatioSuppressesOneSideAndEqualThresholdHasUnitWeight() throws IOException {
        var calls=rank(event(1,"ratioA","0"),event(2,"ratioB","0"),event(3));
        score(calls.get(0),55);
        score(calls.get(1),45);
        score(calls.get(2),100);
        assertEquals(List.of("KEEP","KEEP","KEEP"),column(calls,"decision"));
    }

    @Test void customMinRatioControlsWeightAndLowRatioFilter() throws IOException {
        var out=invoke(table(event(1),event(2,"ratioB","0.02")),"","",0,"--min-ratio","0.02");
        var calls=rows(out,"decisions.tsv");
        assertEquals(List.of("BAD","KEEP"),column(calls,"decision"));
        score(calls.get(1),45*Math.exp(2)+55);
    }

    @Test void cutoffsUseDifferentStrictness() throws IOException {
        var calls=rank(event(1,"readsA","1","readsB","1"),event(2,"readsA","1","readsB","2"),
                event(3,"repeatA","0.7","repeatB","0.7"),event(4,"repeatA","0.71","repeatB","0.71"),
                event(5,"coverageA","2","coverageB","0"),event(6,"coverageA","1","coverageB","0"),
                event(7,"ratioA","0.009","ratioB","0.009"));
        assertEquals(List.of("BAD","KEEP","KEEP","BAD","KEEP","BAD","BAD"),column(calls,"decision"));
        score(calls.get(4),1);
        assertEquals("",calls.get(5).get("rank"));
    }

    @Test void overlappingOppositeStrandPenaltiesStackAtStrictDistanceThresholds() throws IOException {
        List<String> events=new ArrayList<>();
        for (int gap:List.of(9999,10000,39999,40000))
            events.add(event(1,"chrB","1","posB",Integer.toString(1000+gap),"ortB","-","type","ITX",
                    "coverageA","1000","coverageB","1000"));
        var calls=rank(events.toArray(String[]::new));
        score(calls.get(0),10);
        score(calls.get(1),100);
        score(calls.get(2),100);
        score(calls.get(3),1000);
    }

    @Test void adjustmentRequiresCommaAndNumericFirstToken() throws IOException {
        var calls=rank(event(1,"sv_posB_adjusted","2500,2600"),event(2,"sv_posB_adjusted","4500"),
                event(3,"sv_posB_adjusted",",6500"),event(4,"sv_posB_adjusted","8500,"));
        assertEquals(List.of("2500","4000","6000","8500"),column(calls,"posB"));
        assertEquals(List.of("1","2","3","4"),column(calls,"rank"));
    }

    @Test void duplicatesRequireEarlierStrongerSupportAndBothDistancesBelowTen() throws IOException {
        var calls=rank(event(1,"readsA","7","readsB","5"),
                event(2,"posA","1009","posB","9000","sv_posB_adjusted","2009,9000"),
                event(3,"posA","1010","posB","2001"),
                event(4,"posA","1001","posB","2010"),
                event(5,"posA","1003","posB","2003","chrB","3"),
                event(6,"posA","1003","posB","2003","readsA","6","readsB","6"),
                event(7,"posA","1001","posB","2001","readsA","8","readsB","8"));
        assertEquals(List.of("KEEP","DUPLICATE","KEEP","KEEP","KEEP","KEEP","KEEP"),column(calls,"decision"));
        assertEquals("1",calls.get(1).get("duplicate_of"));
        assertEquals("",calls.get(1).get("rank"));
        assertEquals(List.of("1","","2","3","4","5","6"),column(calls,"rank"));
    }

    @Test void earlierRejectedEventStillBlocksWeakerNearbyEvent() throws IOException {
        var calls=rank(event(1,"readsB","10","coverageA","0","coverageB","0"),
                event(1),event(3));
        assertEquals(List.of("BAD","DUPLICATE","KEEP"),column(calls,"decision"));
        assertEquals("1",calls.get(1).get("duplicate_of"));
    }

    @Test void knowledgeCanRescueBadEvidenceAndSortAheadOfReadThrough() throws IOException {
        var out=invoke(table(
                event(1,"type","read_through","sv_inframe","1"),
                event(2,"type","read_through","readsA","0","readsB","0","coverageA","0","coverageB","0"),
                event(3,"sv_inframe","1","type","DEL"),
                event(4,"type","DEL")),
                "B2\tA2\nA2\tB2\n","",0);
        var calls=rows(out,"decisions.tsv");
        score(calls.get(0),20);
        score(calls.get(1),0);
        score(calls.get(2),200);
        score(calls.get(3),10);
        assertEquals(List.of("RT","HQ","LQ","LQ"),column(calls,"initial_rating"));
        assertEquals(List.of("RT","HQ","HQ","HQ"),column(calls,"rating"));
        assertEquals("4",calls.get(1).get("medal"));
        assertEquals(List.of("A3","A4","A2","A1"),column(rows(out,"final_fusions.txt"),"geneA"));
    }

    @Test void descendingReferenceIsASelfPairButCandidateOrderIsSymmetric() throws IOException {
        var out=invoke(table(event(1),event(2,"geneA","A1","geneB","A1"),
                event(3,"geneA","B1","geneB","Q"),event(4,"geneA","B4","geneB","A4")),
                "B1\tA1\nA4\tB4\n","",0);
        assertEquals(List.of("1","4","0","4"),column(rows(out,"decisions.tsv"),"medal"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 descending reference"));
    }

    @Test void unpinnedSpaceDelimitedIntervalsStillFail() throws IOException {
        invoke(table(event(1)),"","KMT2A 11 100 200\n",2);
    }

    @Test void partnerMedalsDependOnOrientationAndJointMembership() throws IOException {
        var out=invoke(table(event(1),event(2),event(3),event(4,"sv_ort",">"),event(5),event(6)),
                "A2\tX\nB3\tX\nB4\tY\nA5\tX\nB5\tY\nA6\tB6\n","",0);
        assertEquals(List.of("0","1","1","2","3","4"),column(rows(out,"decisions.tsv"),"medal"));
    }

    @Test void internalDuplicationsUseOpenIntervalsOnBothBreakpoints() throws IOException {
        List<String> events=new ArrayList<>();
        for (int[] pair:List.of(new int[]{200,300},new int[]{100,400},new int[]{500,900},new int[]{900,600}))
            events.add(event(1,"geneA","X","geneB","X","type","Internal_dup","chrB","1",
                    "posA",""+pair[0],"posB",""+pair[1],"readsA","1","readsB","1"));
        events.add(event(2,"geneA","Y","geneB","Y","type","Internal_dup","chrB","1"));
        var out=invoke(table(events.toArray(String[]::new)),"","X\t1\t100\t900\n",0);
        var calls=rows(out,"decisions.tsv");
        assertEquals(List.of("KEEP","BAD","BAD","BAD","KEEP"),column(calls,"decision"));
        assertEquals(List.of("4","0","0","0","0"),column(calls,"medal"));
        score(calls.get(0),10);
        score(calls.get(4),1);
        assertEquals(List.of("ITD","ITD"),column(rows(out,"final_fusions.txt"),"functional effect"));
    }

    @Test void firstElevenStrongRowsPromoteThenLateFrameAndMedalRulesApply() throws IOException {
        List<String> events=new ArrayList<>();
        for (int n=1;n<=11;n++) events.add(event(n,"coverageA","300","coverageB","300"));
        // k=11; strong in-frame alone stays LQ, weak in-frame and strong with medal 2 promote.
        events.add(event(12,"sv_inframe","1","coverageA","140","coverageB","140"));
        events.add(event(13,"sv_inframe","2","readsA","2","coverageA","130","coverageB","130"));
        events.add(event(14,"sv_inframe","1","sv_ort",">","coverageA","60","coverageB","60"));
        var out=invoke(table(events.toArray(String[]::new)),"B14\tX\n","",0);
        var calls=rows(out,"decisions.tsv");
        for (int i=0;i<11;i++) {
            assertEquals("HQ",calls.get(i).get("rating"));
            assertEquals(Integer.toString(i+1),calls.get(i).get("rank"));
        }
        assertEquals(List.of("LQ","HQ","HQ"),column(calls.subList(11,14),"rating"));
        assertEquals(List.of("14","12","13"),column(calls.subList(11,14),"rank"));
    }

    @Test void weakRowsNeedFrameEvidenceToPromoteEvenEarly() throws IOException {
        var calls=rank(event(1,"readsA","2"),event(2,"readsB","2","sv_inframe","0,1"),
                event(3,"readsA","0","sv_inframe","3"));
        assertEquals(List.of("LQ","HQ","LQ"),column(calls,"rating"));
        assertEquals(List.of("2","1","3"),column(calls,"rank"));
    }

    @Test void effectsFollowFrameThenCodingFeatures() throws IOException {
        var out=invoke(table(event(1,"featureA","intron"),event(2,"featureB","intron"),
                event(3,"featureA","intron","featureB","3utr"),event(4),
                event(5,"sv_inframe","2,1","featureB","intron")),"","",0);
        var finalRows=rows(out,"final_fusions.txt");
        assertEquals(List.of("A5","A1","A2","A3","A4"),column(finalRows,"geneA"));
        assertEquals(List.of("Fusion","NLoss","CLoss","other","Fusion"),column(finalRows,"functional effect"));
    }

    @Test void noResultRetainsDecisionsAndNoFinalData() throws IOException {
        var out=invoke(table(event(1,"readsA","0","readsB","2")),"","",0);
        assertEquals(List.of("BAD"),column(rows(out,"decisions.tsv"),"decision"));
        assertTrue(rows(out,"final_fusions.txt").isEmpty());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void absentInputSkips() throws IOException { invoke(null,"","",3); }

    @ParameterizedTest
    @ValueSource(strings={"readsA","matchA","repeatB","coverageB","ratioA","posB"})
    void rejectNonNumericFieldsWithoutPublishingPartialResults(String column) throws IOException {
        invoke(table(event(1),event(2,column,"NaN")),"","",2);
    }

    @Test void missingRequiredColumnFails() throws IOException {
        invoke(table(event(1)).replace("readsA","unknown"),"","",2);
    }

    @Test void existingOutputPreserved() throws IOException {
        var marker=Files.writeString(Files.createDirectory(dir.resolve("out")).resolve("marker"),"keep");
        invoke(table(event(1)),"","",2);
        assertEquals("keep",Files.readString(marker));
    }
}
