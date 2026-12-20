/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.UUID;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class HlaCopyReviewTest {
    @TempDir Path root;
    private static final String REGION="PRIVATE_REGION";
    private static final String HEADER="region\tHLA_A_type1\tHLA_A_type2\tLossAllele\tKeptAllele\t"
            +"numMisMatchSitesCov\tHLA_type1copyNum_withBAFBin\tHLA_type1copyNum_withBAFBin_upper\t"
            +"HLA_type2copyNum_withBAFBin\tHLA_type2copyNum_withBAFBin_upper\tPVal_unique\tsequenza_minor\n";
    private static final String ROW=REGION+"\ta\tb\tb\ta\t11\t1.5\tNA\t0.4\t0.6\t1e-3\t0\n";

    private Path invoke(int expected,Path input) throws IOException {
        Path dir=root.resolve(UUID.randomUUID().toString());
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(expected,HlaCopyCli.run(new String[]{"review","--input",input.toString(),
                    "--out",dir.toString()},stream,stream),log::toString);
        }
        assertFalse(log.toString().contains(REGION));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertFalse(warnings(dir).contains(REGION));
        if (expected!=0) assertFalse(Files.exists(dir.resolve("review.tsv")));
        return dir;
    }

    private Path run(int code,String content) throws IOException {
        return invoke(code,Files.writeString(root.resolve("input.tsv"),content));
    }

    private static String warnings(Path dir) throws IOException {
        return Files.readString(dir.resolve("WARNINGS.md"));
    }

    private static List<Map<String,String>> results(Path dir) throws IOException {
        var rows=new ArrayList<Map<String,String>>();
        try (var table=AnalysisFileSupport.open(dir.resolve("review.tsv"),"comparison","missing_fields")) {
            for (var row:table) {
                assertTrue(row.isConsistent());
                rows.add(new HashMap<>(row.toMap()));
            }
        }
        return rows;
    }

    private static String edit(String id,int column,String value) {
        String[] fields=ROW.stripTrailing().split("\t");
        fields[0]=id;
        fields[column]=value;
        return String.join("\t",fields)+"\n";
    }

    @Test void lostSecondKeptUpperUnusedAndAncillaryColumnsIgnored() throws IOException {
        var dir=run(0,"other\t"+HEADER+"123\t"+ROW);
        var r=results(dir).get(0);
        assertEquals("BOTH",r.get("comparison"));
        assertEquals("yes",r.get("imbalance"));
        assertEquals("yes",r.get("lohhla_candidate"));
        assertEquals("yes",r.get("sequenza_candidate"));
        assertEquals("0.6",r.get("lost_upper"));
        assertEquals("0.4",r.get("lost_copy"));
        assertEquals("1.5",r.get("kept_copy"));
        assertEquals(".",r.get("missing_fields"));
        assertFalse(r.containsKey("other"));
        assertTrue(warnings(dir).contains("No final loss"));
    }

    @Test void swappedAllelesAndNegativeCopyPreserveRoles() throws IOException {
        var dir=run(0,HEADER+REGION+"\tb\ta\tb\ta\t22\t-0.15\t0.6\t2.9\tNA\t0\t1\n");
        var r=results(dir).get(0);
        assertEquals("LOHHLA_ONLY",r.get("comparison"));
        assertEquals("-0.15",r.get("lost_copy"));
        assertEquals("2.9",r.get("kept_copy"));
        assertTrue(warnings(dir).contains("negative raw"));
        assertTrue(warnings(dir).contains("manual review"));
    }

    @Test void neverInfersLossFromSmallerCopyWhenRoleDisagrees() throws IOException {
        var dir=run(0,HEADER+REGION+"\ta\tb\ta\tb\t22\t1.1\t0.6\t0.1\t0.4\t0.001\t2\n");
        var r=results(dir).get(0);
        assertEquals("1.1",r.get("lost_copy"));
        assertEquals("no",r.get("lost_copy_ok"));
        assertEquals("no",r.get("kept_copy_ok"));
        assertEquals("NEITHER",r.get("comparison"));
    }

    @Test void strictP137BoundariesAreIndependent() throws IOException {
        String[] flags={"imbalance","lost_copy_ok","lost_upper_ok","kept_copy_ok","sites_ok"};
        var dir=run(0,HEADER+edit("p",10,"0.01")+edit("loss",8,"0.5")+edit("ci",9,"0.7")
                +edit("kept",6,"0.75")+edit("sites",5,"10"));
        var table=results(dir);
        assertEquals(flags.length,table.size());
        for (int i=0;i<flags.length;i++) {
            var row=table.get(i);
            for (int j=0;j<flags.length;j++) assertEquals(i==j ? "no":"yes",row.get(flags[j]));
            assertEquals("no",row.get("lohhla_candidate"));
            assertEquals("SEQUENZA_ONLY",row.get("comparison"));
        }
        assertTrue(warnings(dir).contains("5 discordant"));
    }

    @Test void decimalValuesThatWouldRoundToThresholds() throws IOException {
        String row=REGION+"\ta\tb\tb\ta\t11\t0.75000000000000000001\tNA\t0.49999999999999999999"
                +"\t0.699999999999999999999\t0.0099999999999999999999\t0\n";
        assertEquals("BOTH",results(run(0,HEADER+row)).get(0).get("comparison"));
    }

    @Test void eachMissingComponentKeepsLohhlaUnknown() throws IOException {
        int[] columns={3,4,5,6,8,9,10};
        String[] missing={"LossAllele","KeptAllele","numMisMatchSitesCov","kept_copy","lost_copy","lost_upper","PVal_unique"};
        var text=new StringBuilder(HEADER);
        for (int column:columns) text.append(edit("row"+column,column,"NA"));
        var table=results(run(0,text.toString()));
        assertEquals(columns.length,table.size());
        for (int i=0;i<columns.length;i++) {
            var row=table.get(i);
            assertEquals("NA",row.get("lohhla_candidate"));
            assertEquals("yes",row.get("sequenza_candidate"));
            assertEquals("INCOMPLETE",row.get("comparison"));
            assertEquals(missing[i],row.get("missing_fields"));
        }
        assertEquals("NA",table.get(0).get("lost_copy"));
        assertEquals("NA",table.get(0).get("lost_upper"));
        assertEquals("NA",table.get(6).get("imbalance"));
        assertEquals("yes",table.get(5).get("imbalance"));
    }

    @Test void sequenzaAbsentOrUnknownLeavesIndependentResult() throws IOException {
        for (String text:List.of(HEADER.replace("\tsequenza_minor","")+ROW.replace("\t0\n","\n"),
                HEADER+edit("row",11,"NA"))) {
            Path dir=run(0,text);
            var row=results(dir).get(0);
            assertEquals("yes",row.get("lohhla_candidate"));
            assertEquals("NA",row.get("sequenza_candidate"));
            assertEquals("INCOMPLETE",row.get("comparison"));
            assertEquals("sequenza_minor",row.get("missing_fields"));
            assertTrue(warnings(dir).contains("sequenza_minor"));
        }
    }

    @Test void noEvidenceCannotBeCalledNegative() throws IOException {
        var dir=run(0,HEADER+REGION+"\ta\tb\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n");
        var r=results(dir).get(0);
        assertEquals("NA",r.get("lohhla_candidate"));
        assertEquals("NA",r.get("sequenza_candidate"));
        assertEquals("INCOMPLETE",r.get("comparison"));
        assertTrue(warnings(dir).contains("NO_RESULT"));
        var empty=run(0,HEADER);
        assertTrue(results(empty).isEmpty());
        assertTrue(warnings(empty).contains("NO_RESULT"));
    }

    @Test void rejectsInconsistentRolesAndMissingIdentifiers() throws IOException {
        for (String row:List.of(edit(REGION,3,"a"),edit(REGION,4,"x"),edit(REGION,3,"x"),
                edit(REGION,2,"a"),edit(REGION,1,"NA"),edit(REGION,0,"NA"),edit(REGION,4,""))) {
            run(2,HEADER+row);
        }
    }

    @Test void pairKeyIndependentOfAlleleOrderAndNoPartialOutput() throws IOException {
        run(2,HEADER+ROW+ROW);
        run(2,HEADER+ROW+REGION+"\tb\ta\tb\ta\t11\t0.4\t0.6\t1.5\tNA\t1e-3\t0\n");
        var dir=run(0,HEADER+ROW+ROW.replace("\tb\tb\t","\tc\tc\t")+edit("other",5,"13"));
        assertEquals(3,results(dir).size());
    }

    @Test void corruptValuesFailWithoutLeakingMeasurements() throws IOException {
        for (String row:List.of(edit("row",10,"1.1"),edit("row",10,"-0.1"),edit("row",10,"NaN"),
                edit("row",5,"11.5"),edit("row",5,"-1"),edit("row",6,"Infinity"),edit("row",9,"."),
                edit("row",8,REGION),edit("row",11,"-1"),edit("row",11,"0.5"),"short\trow\n")) {
            run(2,HEADER+ROW+row);
        }
        run(2,HEADER.replace("PVal_unique","PVal")+ROW);
        run(2,HEADER.replace("sequenza_minor","region")+ROW);
    }

    @Test void absentTableSkipsAnalysis() throws IOException {
        var dir=invoke(3,root.resolve("absent.tsv"));
        assertTrue(warnings(dir).contains("SKIP3"));
    }
}
