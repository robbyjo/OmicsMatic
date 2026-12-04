/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IbdWorkflowCliTest {
    @TempDir Path root;
    @Test void reportedCutoffIncludesEqualityAndRetainsOriginalCalls() throws Exception {
        Path in=root.resolve("calls"), out=root.resolve("filtered");
        Files.writeString(in,"a\t1\tb\t2\t22\t10\t20\t2.999\na\t2\tb\t1\t22\t21\t40\t3.000\n");
        assertEquals(0,IbdWorkflowCli.run(new String[]{"--method","filter","--segments",in.toString(),"--min-reported-cm","3","--out",out.toString()},System.out,System.err));
        try(var reader=IbdSegments.reader(out.resolve("results/filtered.ibd.gz"))) {
            assertEquals("a\t2\tb\t1\t22\t21\t40\t3.000",reader.readLine());
            assertNull(reader.readLine());
        }
    }
    @Test void missingRuntimeSkipsAndBadPairFailsWithAction() throws Exception {
        Path out=root.resolve("skip");
        assertEquals(3,IbdWorkflowCli.run(new String[]{"--method","detect","--home",root.toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_ibd_tools.py"));
        Path in=root.resolve("bad"), failed=root.resolve("failed");
        Files.writeString(in,"a 1 a 1 22 10 20 4\n");
        assertEquals(2,IbdWorkflowCli.run(new String[]{"--method","filter","--segments",in.toString(),"--min-reported-cm","3","--out",failed.toString()},System.out,System.err));
        assertFalse(Files.exists(failed.resolve("results")));
    }
    @Test void frequencyDenominatorUsesIncludedCompleteDiploidGenotypes() throws Exception {
        assertEquals(3,IbdSegments.mac("0.001",1001));
        assertEquals(2,IbdSegments.mac("0.001",1000));
        Path v=root.resolve("vcf"), exclusions=root.resolve("exclude");
        String header="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";
        Files.writeString(v,header+"22\t1\t.\tA\tG\t.\t.\t.\tGT:DP\t0|1:5\t1:9\n");
        assertThrows(java.io.IOException.class,()->IbdSegments.cohort(v,null,true));
        Files.writeString(exclusions,"b\n");
        assertEquals(1,IbdSegments.cohort(v,exclusions,true).samples().size());
    }
}
