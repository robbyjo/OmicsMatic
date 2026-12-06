/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class OmniPathTfTargetsTest {
    @TempDir Path temp;
    private static final String HEADER = "regulator\ttarget\tmode_of_regulation\tinteraction_sources\tconfidence_level\ttf_target_literature_support\tcollection\textra\n";
    private Map<String,String> inputs(String geneText,String names,String edges) throws Exception {
        Path q=temp.resolve("genes.tsv"), db=temp.resolve("db.tsv"), table=temp.resolve("source.tsv");
        Files.writeString(q,"gene\n"+geneText);
        Files.writeString(db,"symbol\tgenename\tcancer_max_rank\n"+names);
        Files.writeString(table,HEADER+edges);
        return new HashMap<>(Map.of("genes",q.toString(),"genedb",db.toString(),"interactions",table.toString(),"collection","pancancer"));
    }
    private static String edge(String r,String t,String mode,String grade,String reference,String collection,String extra) {
        return String.join("\t",r,t,mode,"study",grade,reference,collection,extra)+"\n";
    }
    private static List<List<String>> rows(Path path) throws Exception {
        var rows=new ArrayList<List<String>>();
        try(var data=new OmniPathTable(path)) {
            for(String[] row;(row=data.next())!=null;) rows.add(Arrays.asList(row));
        }
        return rows;
    }

    @Test void originalSortManyToManyMembershipAndMarkup() throws Exception {
        String ab=edge("A","B","Stimulation","B","pub","pancancer","1");
        var opts=inputs("A\nB\nA\n","A\t<b>Gene</b>&amp; X\t0.7\nB\tBeta\t0.8\nB\tBeta isoform\t0.95\n",
            ab+ab+edge("B","A","Repression","A","NA","pancancer","1")+
            edge("X","A","NA","C","NA","pancancer","1")+edge("B","X","NA","D","NA","pancancer","1")+
            edge("A","X","NA","E","NA","pancancer","1")+edge("A","A","NA","A","NA","global","1"));
        var manifest=new HashMap<String,Object>();
        OmniPathTfTargets.run(opts,temp,manifest);
        var report=rows(temp.resolve("tf-targets.tsv"));
        assertEquals(List.of("TF_TARGET_A","TF_TARGET_A","TF_TARGET_B","TF_TARGET_B","TF_D","TF_D","TARGET_C"),
                report.stream().map(x->x.get(8)).toList());
        assertEquals("0.95",report.get(0).get(9));
        assertEquals("0.95",report.get(2).get(10));
        assertEquals("NA",report.get(6).get(1));
        assertEquals(3,rows(temp.resolve("one-endpoint.tsv")).size());
        var nodes=rows(temp.resolve("network-nodes.tsv"));
        assertTrue(nodes.stream().anyMatch(x->x.get(4).equals("Gene & X") && x.get(5).equals("Regulator/target")));
        assertEquals(3,nodes.size());
        assertEquals(List.of("B","A","A","Repression","Repression: confidence level A","to","150","TRUE","darkred"),
                rows(temp.resolve("network-edges.tsv")).get(0));
        assertEquals(2,manifest.get("query_genes"));
    }

    @Test void fullRowDistinctAndUndefinedSourceFactorArePreserved() throws Exception {
        var opts=inputs("R\nT\n","R\tname\t1\nT\ttarget\t0\n",
            edge("R","T","Stimulation","A","NA","pancancer","foo")+
            edge("R","T","Stimulation","A","NA","pancancer","bar"));
        OmniPathTfTargets.run(opts,temp,new HashMap<>());
        assertEquals("NA",rows(temp.resolve("tf-targets.tsv")).get(0).get(8));
        assertTrue(rows(temp.resolve("network-edges.tsv")).isEmpty());
        assertTrue(rows(temp.resolve("network-nodes.tsv")).isEmpty());
    }

    @Test void graphCutoffAndThresholdDoNotTruncateAnnotation() throws Exception {
        var genes=new StringBuilder("R\n"); var data=new StringBuilder();
        for(int i=0;i<205;i++) {
            String t="T"+(1000+i);
            genes.append(t).append('\n');
            data.append(edge("R",t,"NA","B","NA","pancancer","x"));
        }
        var opts=inputs(genes.toString(),"R\tRegulator\t1\n",data.toString());
        OmniPathTfTargets.run(opts,temp,new HashMap<>());
        assertEquals(205,rows(temp.resolve("tf-targets.tsv")).size());
        var edges=rows(temp.resolve("network-edges.tsv"));
        assertEquals(150,edges.size());
        assertEquals("T1149",edges.get(149).get(1));
        assertEquals("NA",edges.get(0).get(8));
        assertEquals(151,rows(temp.resolve("network-nodes.tsv")).size());
        opts.put("min-confidence","A");
        Path strict=Files.createDirectory(temp.resolve("strict"));
        OmniPathTfTargets.run(opts,strict,new HashMap<>());
        assertTrue(rows(strict.resolve("tf-targets.tsv")).isEmpty());
    }
}
