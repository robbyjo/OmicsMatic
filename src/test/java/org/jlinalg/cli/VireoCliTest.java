/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VireoCliTest {
    @TempDir Path temp;
    private static final String HEADER="cell\tdonor_id\tprob_max\tprob_doublet\tn_vars\tbest_singlet\tbest_doublet\tdoublet_logLikRatio\n";
    private static String call(String id,String label) {
        return id+"\t"+label+"\t9.00e-01\t0.0\t15\tA\tA,B\t0.0\n";
    }
    @Test void preservesOriginalLabelsAndBarcodeSuffixes() throws Exception {
        Path input=temp.resolve("donor_ids.tsv"), out=temp.resolve("result");
        Files.writeString(input,HEADER+call("AAA-2","A")+call("BBB-1","unassigned")+call("CCC-1","doublet"));
        assertEquals(0,VireoCli.run(new String[]{"--method","singlets","--input",input.toString(),"--out",out.toString()},System.out,System.err));
        assertEquals(List.of("cell\tdonor_id","AAA-2\tA"),Files.readAllLines(out.resolve("results/singlets.tsv")));
    }
    @Test void duplicateCellsAndInvalidProbabilitiesWithholdResults() throws Exception {
        Path input=temp.resolve("calls"),out=temp.resolve("invalid");
        Files.writeString(input,HEADER+call("a","A")+call("a","A"));
        assertEquals(2,VireoCli.run(new String[]{"--method","singlets","--input",input.toString(),"--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("results"))); assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        Path matrix=temp.resolve("matrix");Files.writeString(matrix,"cell\tA\tB\na\tNaN\t1\n");
        assertThrows(java.io.IOException.class,()->VireoAssignments.probabilities(matrix,List.of("a")));
    }
    @Test void preservesPreRoundingBestPairWhenPrintedProbabilitiesTie() throws Exception {
        Files.writeString(temp.resolve("donor_ids.tsv"),HEADER+"x\tdoublet\t0.01\t0.30\t18\tB\tB,A\t10\n");
        Files.writeString(temp.resolve("prob_doublet.tsv.gz"),"cell\tA,B\tA,C\tB,A\tB,C\tC,A\tC,B\nx\t0.01\t0.30\t0.30\n");
        var audit=VireoDoublets.annotate(temp,List.of("A","B","C"),List.of("x"));
        assertEquals(1,audit.differingDoubletCalls());
        assertEquals("x\tdoublet\tB,A\tB,C",Files.readAllLines(temp.resolve("model-best-pair.tsv")).get(1));
        try(var in=IbdSegments.reader(temp.resolve("model-pair-probabilities.tsv.gz"))) {
            assertEquals("cell\tA,B\tA,C\tB,C",in.readLine());
            assertEquals("x\t0.01\t0.30\t0.30",in.readLine());
        }
    }
    @Test void enforcesMembershipAndReportsSkippedDependency() throws Exception {
        Path input=temp.resolve("calls");Files.writeString(input,HEADER+call("z","A"));
        assertThrows(java.io.IOException.class,()->VireoAssignments.extract(input,temp.resolve("selected"),List.of("x")));
        Path out=temp.resolve("skip");
        assertEquals(3,VireoCli.run(new String[]{"--method","assign","--python",temp.resolve("absent").toString(),"--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("results"))); assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("vireoSNP==0.5.8"));
    }
}
