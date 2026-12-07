/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DexSeqNativeTest {
    @TempDir Path root;
    private String make(String name,String s) throws IOException {return Files.writeString(root.resolve(name),s).toString();}
    private int run(String output,String... args) {
        List<String> all=new ArrayList<>(List.of(args));all.add("--out");all.add(root.resolve(output).toString());
        return DexSeqNative.run(all.toArray(String[]::new),System.out,System.err);
    }
    private List<Map<String,String>> table(String f) throws IOException {
        var lines=Files.readAllLines(root.resolve(f));String[] h=lines.get(0).split("\t");List<Map<String,String>> rows=new ArrayList<>();
        for(String l:lines.subList(1,lines.size())) {
            String[] v=l.split("\t",-1);assertEquals(h.length,v.length);
            Map<String,String> row=new HashMap<>();for(int i=0;i<h.length;i++) row.put(h[i],v[i]);rows.add(row);
        }
        return rows;
    }
    @Test void htseqImportOtherCountsOrderingAnnotationAndNormalization() throws Exception {
        make("A.txt","G:001 3\nG:002 6\nH:001 2\n_ambiguous 7\n");
        make("B.txt","G:001 6\nG:002 12\nH:001 4\n_ambiguous 0\n");
        String manifest=make("files.tsv","sample_id\tpath\nA\tA.txt\nB\tB.txt\n");
        String gff=make("exons.gff","chr2\tD\texonic_part\t1\t2\t.\t+\t.\tgene_id \"G\"; exonic_part_number \"001\"; transcripts \"t1+t2\"\n"
            +"chr2\tD\texonic_part\t3\t4\t.\t+\t.\tgene_id \"G\"; exonic_part_number \"002\"; transcripts \"t1\"\n"
            +"chrX\tD\texonic_part\t6\t7\t.\t.\t.\tgene_id \"H\"; exonic_part_number \"001\"; transcripts \"t8\"\n");
        assertEquals(0,run("prep","prepare-counts","--count-files",manifest,"--flattened-gff",gff,"--normalize","true"));
        var rows=table("prep/other-counts.tsv");assertEquals(3,rows.size());assertEquals("E001",rows.get(0).get("feature_id"));
        assertEquals("6",rows.get(0).get("A"));assertEquals("6",rows.get(1).get("B"));assertEquals("0",rows.get(2).get("A"));
        assertEquals("t1+t2",table("prep/ranges.tsv").get(0).get("transcripts"));assertEquals("*",table("prep/ranges.tsv").get(2).get("strand"));
        assertEquals(Math.sqrt(2),Double.parseDouble(table("prep/size-factors.tsv").get(1).get("sizeFactor")),1e-12);
        assertEquals(4.5,Double.parseDouble(table("prep/feature-summary.tsv").get(0).get("exonBaseVar")),0);
        make("B.txt","G:002 12\nG:001 6\nH:001 4\n_ambiguous 0\n");
        assertEquals(2,run("bad","prepare-counts","--count-files",manifest));assertFalse(Files.exists(root.resolve("bad/counts.tsv")));
    }
    @Test void alternateCountsAndQuantifierRounding() throws Exception {
        String a=make("a","gene_id\tfeature_id\tS\nG one\tE:1\t2.5\nG one\tE2\t1.5\n");
        String alt=make("b","gene_id\tfeature_id\tS\nG one\tE:1\t3.5\nG one\tE2\t7\n");
        assertEquals(2,run("n","prepare-counts","--counts",a));
        assertEquals(0,run("y","prepare-counts","--counts",a,"--alternative-counts",alt,"--round-counts","true"));
        var row=table("y/counts.tsv").get(0);assertEquals("Gone",row.get("gene_id"));assertEquals("E1",row.get("feature_id"));assertEquals("2",row.get("S"));
        assertEquals("4",table("y/other-counts.tsv").get(0).get("S"));assertTrue(Files.exists(root.resolve("y/WARNINGS.md")));
    }
    @Test void geneQUsesTestedBinCountsAndLiteralMinimaWithTies() throws Exception {
        String f=make("results","groupID\tfeatureID\tpvalue\tpadj\nA\tE1\t0.10\t0.20\nA\tE2\t0.20\t0.30\nA\tE3\t0.001\tNA\n"
                +"B\tE1\t0.10\t0.20\nC\tE1\t0.5\t0.7\nD\tE1\tNA\tNA\n");
        assertEquals(0,run("q","per-gene-qvalue","--results",f));
        var q=table("q/gene-qvalues.tsv");assertEquals(3,q.size());
        assertEquals("2",q.get(0).get("tested_features"));assertEquals("0.1",q.get(0).get("min_pvalue"));
        assertEquals(.195,Double.parseDouble(q.get(0).get("qvalue")),1e-14);assertEquals(q.get(0).get("qvalue"),q.get(1).get("qvalue"));
        assertEquals(1.75/3,Double.parseDouble(q.get(2).get("qvalue")),1e-14);
        assertEquals(2,run("degenerate","per-gene-qvalue","--results",make("one","groupID\tfeatureID\tpvalue\tpadj\nG\tE\t0.1\t0.2\n")));
        assertEquals(3,run("missing","per-gene-qvalue","--results",root.resolve("absent").toString()));
    }
    @Test void usageHonorsSampleIdentityAndZerosAndPreservesSuppliedFractions() throws Exception {
        String m=make("m","sample_id\tcondition\nB\tdisease\nA\tcontrol\nC\tcontrol\n");
        String a=make("expr","gene_id\tfeature_id\tA\tB\tC\nG\tt1\t1\t6\t0\nG\tt2\t2\t2\t0\n");
        assertEquals(0,run("u","usage","--abundance",a,"--samples",m,"--reference","control","--test","disease"));
        var first=table("u/usage.tsv").get(0);assertEquals("1",first.get("n_reference"));assertEquals("0.333",first.get("IF1"));
        assertEquals(.417,Double.parseDouble(first.get("dIF")),1e-14);assertEquals("NA",table("u/fractions.tsv").get(1).get("C"));
        String s=make("frac","gene_id\tfeature_id\tA\tB\tC\nG\tt1\t0.33334\t0.7\tNA\n");
        assertEquals(0,run("u2","usage","--fractions",s,"--samples",m,"--reference","control","--test","disease"));
        assertEquals("0.33334",table("u2/usage.tsv").get(0).get("IF1"));
    }
    @Test void printedDifIsAuthoritativeAndSeparateForEachContrast() throws Exception {
        String h="Gene name\tIsoform ID\tCondition 1\tCondition 2\tIF1\tIF2\tdIF\tIsoform switch q-value\n";
        String f=make("sw",h+"G\tA\tX\tY\t0.2\t0.301\t0.100\t0.02\nG\tB\tX\tY\t0.8\t0.699\t-0.101\t0.049\n"
                +"G\tA\tX\tZ\t0.1\t0.29\t0.190\t0.050\nNA\tC\tX\tY\t0.8\t0.1\t-0.7\tNA\n");
        assertEquals(0,run("s","switches","--results",f));
        var rows=table("s/switches.tsv");
        assertEquals("false",rows.get(0).get("passes_strict_screen"));assertEquals("true",rows.get(1).get("passes_strict_screen"));
        assertEquals("0.02",rows.get(1).get("minimum_supplied_q_for_gene_in_contrast"));
        assertEquals("false",rows.get(2).get("passes_strict_screen"));assertEquals("0.05",rows.get(2).get("minimum_supplied_q_for_gene_in_contrast"));
        assertEquals("NA",rows.get(3).get("passes_strict_screen"));assertEquals("NA",rows.get(3).get("minimum_supplied_q_for_gene_in_contrast"));
    }
}
