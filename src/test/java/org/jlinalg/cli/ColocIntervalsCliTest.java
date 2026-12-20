/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class ColocIntervalsCliTest {
    @TempDir Path dir;
    private static final String SUMMARY="comparison\tnsnps\th0\th1\th2\th3\th4\tp1\tp2\tp12\n";
    private static final String ROW="A\t100\t.01\t.02\t.03\t.14\t.8\t.0001\t.0001\t.00001";
    private static final String RULE="H4 > 0.8 & H4/H3 > 5";
    private static final String COLS="\"PP0\"\t\"PP1\"\t\"PP2\"\t\"PP3\"\t\"PP4\"\t\"NsnpsColoc\""
            +"\t\"sensitivityRule\"\t\"sensitivityp12lower\"\t\"sensitivityp12upper\"\t\"note\""
            +"\t\"sensitivityPassrule\"\t\"PP4_PP3\"\n";
    private static final String STUDY="\"ENSG00000000001\"\t.01\t.02\t.03\t.1\t.84\t123\t\""+RULE
            +"\"\tNA\tNA\t\"ok\"\t\"FAIL\"\t8.4";
    private static final String EMPTY="\"ENSG00000000002\"\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA"
            +"\t\"No shared variants\"\tNA\tNA";
    private Path out() {return dir.resolve("out");}
    private String run(int code,String data,String... more) throws Exception {
        Path file=dir.resolve("trait.tsv");
        if (data!=null) Files.writeString(file,data);
        List<String> args=new ArrayList<>(List.of("intervals","--summary",file.toString(),
                "--out",out().toString(),"--no-config","--no-log"));
        args.addAll(Arrays.asList(more));
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes)) {
            assertEquals(code,ColocSignalsCli.run(args.toArray(String[]::new),stream,stream),bytes.toString());
        }
        if (code!=0) assertFalse(Files.exists(out().resolve("intervals.tsv")));
        return bytes.toString();
    }
    private Map<String,String> decision(int i) throws IOException {
        var lines=Files.readAllLines(out().resolve("decisions.tsv"));
        String[] names=lines.get(0).split("\t"), row=lines.get(i).split("\t",-1);
        assertEquals(names.length,row.length);
        var result=new HashMap<String,String>();
        for (int k=0;k<row.length;k++) assertNull(result.put(names[k],row[k]));
        return result;
    }
    @Test void thresholdAtEqualityFailsBeforeRange() throws Exception {
        run(0,SUMMARY+ROW,"--rule",RULE);
        var d=decision(1);
        assertEquals("FAIL",d.get("call"));
        assertEquals("1",d.get("runs"));
        assertEquals("25",d.get("n_pass"));
        assertTrue(Double.parseDouble(d.get("lower"))>1e-5);
        assertEquals(1e-4,Double.parseDouble(d.get("upper")));
        assertEquals("NA",d.get("paper_call"));
        assertEquals("OK",d.get("admission"));
    }
    @Test void ratioAtEqualityFailsEvenWhenH4Passes() throws Exception {
        run(0,SUMMARY+ROW.replace(".01\t.02\t.03\t.14\t.8","0\t0\t.01\t.165\t.825"),"--rule",RULE);
        assertEquals("FAIL",decision(1).get("call"));
    }
    @Test void fullyPassingTwoPointGridIncludesBothEndpoints() throws Exception {
        run(0,SUMMARY+ROW,"--rule","H4 > 0","--points","2");
        assertEquals(List.of("NA","A","1","1","2","1.0E-8","1.0E-4","OK"),
                Arrays.asList(Files.readAllLines(out().resolve("intervals.tsv")).get(1).split("\t")));
    }
    @Test void disjointRulePreservesHole() throws Exception {
        String msg=run(0,SUMMARY+ROW,"--rule","H4 < 0.01 | H4 > 0.9");
        assertTrue(msg.contains("gaps"));
        var rows=Files.readAllLines(out().resolve("intervals.tsv"));
        assertEquals(3,rows.size());
        assertEquals("2",decision(1).get("runs"));
        assertTrue(Integer.parseInt(rows.get(1).split("\t")[4])+1<Integer.parseInt(rows.get(2).split("\t")[3]));
    }
    @Test void zeroPassingPointsHaveNoBounds() throws Exception {
        run(0,SUMMARY+ROW,"--rule","H4 > 1");
        var d=decision(1);
        assertEquals("NA",d.get("lower"));
        assertEquals("NA",d.get("upper"));
        assertEquals("0",d.get("n_pass"));
        assertEquals(1,Files.readAllLines(out().resolve("intervals.tsv")).size());
    }
    @Test void publishedValuesAreComparedIndependently() throws Exception {
        String msg=run(0,COLS+STUDY+"\n"+EMPTY,"--format","p201");
        assertTrue(msg.contains("PRIOR DISCREPANCY") && msg.contains("DIFFER") && msg.contains("NO_SHARED"));
        var d=decision(1);
        assertEquals("PASS",d.get("call"));
        assertEquals("FAIL",d.get("reported_call"));
        assertEquals("DIFFER",d.get("call_check"));
        assertEquals("DIFFER",d.get("bounds_check"));
        assertEquals(.084/(.16+.084),Double.parseDouble(d.get("paper_h4")),1e-14);
        assertEquals("FAIL",d.get("paper_call"));
        assertTrue(Double.parseDouble(d.get("other_lower"))<Double.parseDouble(d.get("lower")));
        assertEquals("NO_SHARED",decision(2).get("status"));
        assertEquals("NA",decision(2).get("call"));
        assertEquals("NA",decision(2).get("n_pass"));
    }
    @Test void singleSharedVariantKeepsBaselineOnly() throws Exception {
        String msg=run(0,COLS+STUDY.replace(".1\t.84\t123","0\t.94\t1").replace("8.4","Inf"),"--format","p201");
        assertTrue(msg.contains("SINGLE_VARIANT"));
        assertEquals("PASS",decision(1).get("call"));
        assertEquals("NA",decision(1).get("n_pass"));
        assertEquals("UNAVAILABLE",decision(1).get("bounds_check"));
    }
    @Test void adjustedGridRejectedWithoutMaskingInitialDecision() throws Exception {
        String msg=run(0,COLS+STUDY.replace("\t123\t","\t13563\t"),"--format","p201");
        assertTrue(msg.contains("GRID_REJECTED"));
        assertEquals("PASS",decision(1).get("call"));
        assertEquals(1.0/13564,Double.parseDouble(decision(1).get("p1")));
        assertEquals("UNAVAILABLE",decision(1).get("admission"));
        assertEquals("NA",decision(1).get("lower"));
    }
    @Test void invalidPriorsRemainFlagged() throws Exception {
        String msg=run(0,SUMMARY+ROW.replace("\t100\t","\t6000\t"),"--rule","H4 > 0");
        assertTrue(msg.contains("SOURCE_ONLY"));
        assertEquals("100",decision(1).get("invalid_points"));
        assertEquals("SOURCE_ONLY",decision(1).get("admission"));
        assertTrue(Files.readString(out().resolve("intervals.tsv")).contains("SOURCE_ONLY"));
    }
    @ParameterizedTest @ValueSource(strings={"rule","p1","p2","p12","points"})
    void rejectP201Overrides(String option) throws Exception {
        assertTrue(run(2,COLS+STUDY,"--format","p201","--"+option,"0.01").contains("Omit overrides"));
    }
    @ParameterizedTest @ValueSource(strings={"H4 >","system('x')","H5 > 0","H4"})
    void rejectUnsafeOrMalformedRules(String rule) throws Exception {
        run(2,SUMMARY+ROW,"--rule",rule);
    }
    @ParameterizedTest @ValueSource(strings={"1","10001","nan"})
    void validateGridSize(String steps) throws Exception {
        run(2,SUMMARY+ROW,"--rule",RULE,"--points",steps);
    }
    @Test void skipMissing() throws Exception {
        assertTrue(run(3,null,"--format","p201").contains("SKIP3"));
    }
    @Test void unsupportedFormatAndInvalidTable() throws Exception {
        run(2,SUMMARY+ROW,"--format","other");
        run(2,SUMMARY+ROW,"--format","p201");
    }
    @Test void preserveExistingDirectory() throws Exception {
        Files.createDirectory(out());
        Path keep=Files.writeString(out().resolve("decisions.tsv"),"unchanged");
        run(2,SUMMARY+ROW,"--rule",RULE);
        assertEquals("unchanged",Files.readString(keep));
    }
}
