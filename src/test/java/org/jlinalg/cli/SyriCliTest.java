/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SyriCliTest {
    @TempDir Path root;
    private static String record(String start,String end,String id,String type) {
        return "chr1\t"+start+"\t"+end+"\t-\t-\tq\t3000\t1000\t"+id+"\t-\t"+type+"\t-\n";
    }
    @Test void inclusiveLengthClippedRepeatUnionAndReviewedIds() throws Exception {
        Path calls=Files.writeString(root.resolve("syri.out"),record("101","1100","i1","INV")+record("2001","4000","i2","INV")
                +record("5001","7000","i3","INV")+record("8001","10000","i4","INV")+record("1","20000","s1","SYN"));
        Path bed=Files.writeString(root.resolve("l1.bed"),"chr1\t1900\t3900\nchr1\t3000\t3750\nchr1\t5000\t6899\n");
        Path removal=Files.writeString(root.resolve("review"),"i4\n"),dest=root.resolve("out");
        String[] args={"--method","inversions","--calls",calls.toString(),"--l1-bed",bed.toString(),"--exclude-ids",removal.toString(),"--out",dest.toString()};
        assertEquals(0,SyriCli.run(args,System.out,System.err));
        var audit=Files.readAllLines(dest.resolve("results/inversions.tsv"));
        assertTrue(audit.get(1).endsWith("1000\t0\tlength"));
        assertTrue(audit.get(2).endsWith("2000\t1900\tL1"));
        assertTrue(audit.get(3).endsWith("2000\t1899\tkeep"));
        assertTrue(audit.get(4).endsWith("reviewed-exclusion"));
        assertEquals(List.of("chr1\t5000\t7000\ti3"),Files.readAllLines(dest.resolve("results/retained.bed")));
        assertEquals(2,SyriCli.run(args,System.out,System.err));
    }

    @Test void noInversionsIsAResultAndUnknownDecisionsFail() throws Exception {
        Path calls=Files.writeString(root.resolve("syri.out"),record("1","900","s1","SYN"));
        Path out=root.resolve("valid");
        assertEquals(0,SyriCli.run(new String[]{"--method","inversions","--calls",calls.toString(),"--out",out.toString()},System.out,System.err));
        assertEquals(0,Files.size(out.resolve("results/retained.bed")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("L1"));
        Path ids=Files.writeString(root.resolve("ids"),"missing\n"),bad=root.resolve("bad");
        assertEquals(2,SyriCli.run(new String[]{"--method","inversions","--calls",calls.toString(),"--exclude-ids",ids.toString(),"--out",bad.toString()},System.out,System.err));
        assertFalse(Files.exists(bad.resolve("results")));
    }

    @Test void unavailableRuntimeWritesActionableSkip() throws Exception {
        Path out=root.resolve("skip");
        assertEquals(3,SyriCli.run(new String[]{"--method","call","--home",root.resolve("absent").toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Install the pinned SyRI"));
        assertFalse(Files.exists(out.resolve("results")));
    }
}
