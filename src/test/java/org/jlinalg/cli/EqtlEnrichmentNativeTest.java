/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import java.io.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class EqtlEnrichmentNativeTest {
    @TempDir Path dir;
    private Path file(String name,String contents) throws IOException {return Files.writeString(dir.resolve(name),contents);}
    private int run(String operation,String... options) {
        var args=new ArrayList<>(List.of(operation)); args.addAll(List.of(options));
        return EqtlEnrichmentNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    private List<Map<String,String>> rows(String file) throws IOException {
        List<String> lines=Files.readAllLines(dir.resolve(file)); var h=lines.get(0).split("\t");
        var out=new ArrayList<Map<String,String>>();
        for(String line:lines.subList(1,lines.size())) {
            String[] f=line.split("\t",-1); assertEquals(h.length,f.length);
            var row=new HashMap<String,String>();for(int i=0;i<f.length;i++) row.put(h[i],f[i]);out.add(row);
        }
        return out;
    }

    @Test void formatsTheBinaryThresholdLikeTheReleasedRTable() {
        double first=0.00755112873515434, last=0.996500667840343;
        double threshold=first+7*((last-first)/9);
        assertEquals("0.776734103594745", EqtlEnrichmentNative.serializedScore(threshold).toPlainString());
    }

    @Test void strictUpperTailConfidenceAndMissingCounts() throws IOException {
        var f=file("counts","id\tx1\tn1\tx2\tn2\tq_overlap\tq_link\tq_total\tfamily_size\n"
                +"A\t2\t4\t3\t8\t3\t1\t4\t3\nB\t0\t4\t0\t8\t0\t0\tNA\t3\n");
        assertEquals(0,run("metrics","--counts",f.toString(),"--out",dir.resolve("fit").toString()));
        var a=rows("fit/metrics.tsv").get(0);
        assertEquals(5.0/33,Double.parseDouble(a.get("p_enr")),1e-14);
        assertEquals(5.0/11,Double.parseDouble(a.get("p_adjust_enr")),1e-14);
        assertEquals(4.0/3,Double.parseDouble(a.get("enrichment")),1e-14);
        assertEquals(0.5+5.0/24,Double.parseDouble(a.get("SE_log_enr")),1e-14);
        assertEquals(1.0/3,Double.parseDouble(a.get("correctGene.ifOverlap")),1e-14);
        assertEquals("NA",rows("fit/metrics.tsv").get(1).get("recall.total"));
        assertEquals(2,run("metrics","--counts",f.toString(),"--out",dir.resolve("fit").toString()));
        assertEquals(3,run("metrics","--counts",dir.resolve("missing").toString(),"--out",dir.resolve("skip").toString()));
        assertFalse(Files.exists(dir.resolve("skip")));
    }

    @Test void prepareAppliesPipDistalAndMeanTssWithDuplicatePartitionHits() throws IOException {
        var eq=file("q","chr\tstart\tend\tvarID_hg38\tgene_hgnc\ttissue\tpip\n"
                +"chr1\t500\t501\trs01\tG\tT\t0.5\nchr1\t500\t501\trs01\tG\tT\t0.5\n"
                +"chr1\t1501\t1502\trs02\tG\tT\t0.9\nchr1\t100\t101\trs03\tG\tT\t0.49\n");
        var bg=file("bg","chr1\t500\t501\trsBG\n");
        var part=file("p","chr1\t100\t1600\tOther\t0\t.\t100\t1600\t255,255,255\nchr1\t500\t501\tABC\nchr1\t100\t600\tExon\n");
        var tss=file("t","chr1\t400\t402\tG\t0\t+\nchr1\t598\t600\tG\t0\t+\n");
        file("p.tsv","#chr\tstart\tend\tTargetGene\tS\nchr1\t499\t501\tG\t2.5\nchr1\t1\t2\tUNKNOWN\t9\n");
        var manifest=file("m","biosample\tpath\tscore_column\tinvert\nB\tp.tsv\tS\ttrue\n");
        assertEquals(0,run("prepare","--eqtls",eq.toString(),"--background",bg.toString(),"--partition",part.toString(),
                "--tss",tss.toString(),"--predictions-manifest",manifest.toString(),"--distances","1,2","--out",dir.resolve("prep").toString()));
        var lines=Files.readAllLines(dir.resolve("prep/variants.bed"));
        assertEquals(3,lines.size()); assertEquals(lines.get(0),lines.get(1));
        assertTrue(lines.get(0).endsWith("\t0")); assertTrue(lines.get(2).endsWith("\t2"));
        assertEquals(2,Files.readAllLines(dir.resolve("prep/background.bed")).size());
        assertEquals("chr1\t499\t501\tB\tG\t-2.5",Files.readString(dir.resolve("prep/predictions.bed")).strip());
    }

    @Test void countsCoordinatesPairsAndDistinctBackgroundIdsAtInclusiveThresholds() throws IOException {
        StringBuilder v=new StringBuilder(), p=new StringBuilder(), b=new StringBuilder();
        for(int i=0;i<8;i++) {
            int start=100+i*10;
            v.append("chr1\t"+start+"\t"+(start+1)+"\tvariant"+i+"\tgene"+i+"\tLiver\t0.8\t10\n");
            p.append("chr1\t"+start+"\t"+(start+1)+"\tA\tgene"+i+"\t"+i+"\n");
            b.append("chr1\t"+start+"\t"+(start+1)+"\trs"+i+"\n");
        }
        v.append("chr1\t130\t131\tvariant3\tgeneOther\tLiver\t0.9\t10\n");
        var vf=file("v",v.toString()); var pf=file("p",p.toString());var bg=file("b",b.toString());
        var map=file("map","tissue\tbiosample\nLiver\tA\n");
        assertEquals(0,run("benchmark","--variants",vf.toString(),"--predictions",pf.toString(),"--background",bg.toString(),
                "--method","existing","--map",map.toString(),"--threshold","3","--steps","3","--out",dir.resolve("bm").toString()));
        var enr=rows("bm/enrichment.tsv");
        var e=enr.stream().filter(r->r.get("threshold").equals("3.0") && r.get("Biosample").equals("all_matches")).findFirst().orElseThrow();
        assertEquals("5",e.get("nVariantsOverlappingEnhancers"));assertEquals("8",e.get("nVariantsGTExTissue"));
        var recall=rows("bm/recall.tsv").stream().filter(r->r.get("threshold").equals("3.0")).findFirst().orElseThrow();
        assertEquals("6",recall.get("nVariantGenePairsOverlappingEnhancers")); assertEquals("5",recall.get("nVariantsOverlappingEnhancersCorrectGene"));
        assertEquals("9",recall.get("total.variants"));
        var dist=rows("bm/distance-enrichment.tsv");assertEquals("7",dist.get(0).get("nCommonVariantsOverlappingEnhancers"));
        assertEquals("5",dist.get(0).get("nVariantsOverlappingEnhancers"));
        assertEquals("8",dist.get(dist.size()-1).get("nVariantsOverlappingEnhancers"));
        assertEquals("NA",rows("bm/distance-recall.tsv").get(1).get("total.variants"));
    }
}
