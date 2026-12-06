/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GgraphWorkflowTest {
    @TempDir Path temp;
    private final ByteArrayOutputStream log=new ByteArrayOutputStream();
    private int run(String... args) {
        List<String> all=new ArrayList<>(List.of("ggraph"));
        all.addAll(List.of(args)); log.reset();
        try (var stream=new PrintStream(log)) {
            return JLinAlgCli.run(all.toArray(String[]::new),stream,stream);
        }
    }
    @Test void originalDivergingScaleUsesSymmetricMidpointAndCensorsBeforeRescaling() throws Exception {
        Path input=Files.writeString(temp.resolve("edges.tsv"),"x\n-Inf\n-3.1\n-3\n-2\n-1\n-.25\n0\n.25\n1\n1.5\n1.6\n2\nInf\nNaN\nNA\n");
        Path out=temp.resolve("colours");
        String[] args={"gradient","--table",input.toString(),"--column","x","--min","-3","--max","1.5","--out",out.toString()};
        assertEquals(0,run(args),log::toString);
        List<String> rows=Files.readAllLines(out.resolve("colours.tsv"));
        var colors=rows.stream().skip(1).map(r->r.split("\t")[1]).toList();
        assertEquals(List.of("white","white","#004488","#6B7DAF","#B5BCD7","#ECEEF5","#FFFFFF",
            "#F8EFF0","#E0BFC3","#D0A0A6","white","white","white","white","white"),colors);
        assertEquals(2,run(args));
        assertEquals(rows,Files.readAllLines(out.resolve("colours.tsv")));
        Path eq=Files.writeString(temp.resolve("constant.tsv"),"score\n2\nInf\n-Inf\nNA\n");
        Path c=temp.resolve("constant");
        assertEquals(0,run("gradient","--table",eq.toString(),"--column","score","--out",c.toString()));
        assertEquals(List.of("score\tedge_colour","2\t#FFFFFF","Inf\t#FFFFFF","-Inf\t#FFFFFF","NA\twhite"),
            Files.readAllLines(c.resolve("colours.tsv")));
    }

    @Test void regulatoryStylingRetainsBoundaryTiesSourceOrderAndDualRoles() throws Exception {
        Path edges=Files.writeString(temp.resolve("interactions.tsv"),"TF\ttarget\timportance\n"
            +"R\tX\t9\nS\tR\t.5\nR\tY\t8\nR\tZ\t8\nR\tQ\t7\nR\tmissing\tNA\nA\tQ\t10\n");
        Path results=Files.writeString(temp.resolve("expr.tsv"),"names\tlogfoldchanges\tpvals_adj\nX\t.05\t.01\n"
            +"Y\t.6\t.01\nZ\t.1\t.001\nZ\t.1\t.001\nR\t-2\t.001\n");
        Path selected=Files.writeString(temp.resolve("include.tsv"),"name\nS\nR\n");
        Path out=temp.resolve("styled");
        assertEquals(0,run("style-regulatory","--interactions",edges.toString(),"--differential",results.toString(),
            "--regulators",selected.toString(),"--top","2","--out",out.toString()),log::toString);
        assertEquals(List.of("from\tto\tweight","R\tX\t9","S\tR\t.5","R\tY\t8","R\tZ\t8"),
            Files.readAllLines(out.resolve("edges.tsv")));
        assertEquals(List.of("name\tfill\tsize\tlabel\tfont\tlabel_size","R\tdarkred\t6.0\tR\t2\t1.0",
            "S\tdarkred\t6.0\tS\t2\t1.0","X\tdarkgreen\t2.0\t\t4\t0.6","Y\tsteelblue1\t4.5\tY\t4\t0.6",
            "Z\tgrey80\t1.5\t\t4\t0.6"),Files.readAllLines(out.resolve("nodes.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("missing importance"));
    }

    @Test void degenerateTargetScalingAndConflictingRows() throws Exception {
        Path edges=Files.writeString(temp.resolve("edges.tsv"),"TF\ttarget\timportance\nT\tA\t3\nT\tB\t1\n");
        Path data=Files.writeString(temp.resolve("expr.tsv"),"names\tlogfoldchanges\tpvals_adj\nA\t-.6\t.01\n");
        Path dest=temp.resolve("one");
        assertEquals(0,run("style-regulatory","--interactions",edges.toString(),"--differential",data.toString(),
            "--top","all","--out",dest.toString()));
        assertTrue(Files.readAllLines(dest.resolve("nodes.tsv")).contains("A\tdarkgreen\t3.25\tA\t4\t0.6"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("lack complete expression"));
        Files.writeString(data,"A\t-.7\t.01\n",StandardOpenOption.APPEND);
        Path fail=temp.resolve("fail");
        assertEquals(2,run("style-regulatory","--interactions",edges.toString(),"--differential",data.toString(),"--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("nodes.tsv")));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("Conflicting"));
    }

    @Test void originalRuntimeFailureIsActionableAndHasNoSuccessfulOutputs() throws Exception {
        Path nodes=Files.writeString(temp.resolve("nodes.tsv"),"name\nA\nB\n");
        Path edges=Files.writeString(temp.resolve("edges.tsv"),"from\tto\tweight\nA\tB\t1\n");
        Path dest=temp.resolve("skip");
        assertEquals(3,run("render-original","--nodes",nodes.toString(),"--edges",edges.toString(),"--style","p100-fig4d",
            "--rscript",temp.resolve("no-Rscript").toString(),"--out",dest.toString()),log::toString);
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Install R"));
        assertFalse(Files.exists(dest.resolve("graph.pdf")));
        assertEquals(2,run("render-original","--nodes",nodes.toString(),"--edges",edges.toString(),"--style","p032-fig3",
            "--layout","manual","--out",temp.resolve("invalid").toString()));
        assertTrue(log.toString().contains("coordinates"));
        assertEquals(2,run("render-original","--nodes",nodes.toString(),"--edges",edges.toString(),"--style","arc",
            "--edge-width","weight","--out",temp.resolve("unmapped").toString()));
        assertTrue(log.toString().contains("no mapping"));
        assertEquals(0,run("--help"));
        assertTrue(log.toString().contains("style-regulatory"));
    }
}
