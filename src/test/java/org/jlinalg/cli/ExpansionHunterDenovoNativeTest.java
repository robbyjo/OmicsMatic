/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ExpansionHunterDenovoNativeTest {
    @TempDir Path root;
    int run(String... args) {return ExpansionHunterDenovoCli.run(args,System.out,System.err);}
    Path file(String name,String contents) throws IOException {
        Path p=root.resolve(name);Files.writeString(p,contents);return p;
    }
    @Test void numpyDrawsAndHistoricalWilcoxonUseReplacementAndMidranks() {
        var labels=new LinkedHashMap<String,String>();
        for(int i=0;i<5;i++) labels.put(""+i,i<2?"case":"control");
        var stats=new EhdnStatistics(labels);
        for(int next:new int[]{3,4,2,4,4,1,2,2,2,4,3,2}) assertEquals(next,stats.draw(5));
        var fresh=new EhdnStatistics(labels);var x=Map.of("0",5.0,"1",6.0,"2",5.0);
        assertEquals(.0744573365893828,fresh.pvalue(x,-1),2e-15);
        assertEquals(11.0/102,fresh.pvalue(x,101));
    }
    @Test void bootstrapIncludesAllSamplesAndOnlyReportsHighCases() {
        var labels=new LinkedHashMap<String,String>();
        for(int i=0;i<21;i++) labels.put(""+i,i==0?"case":"control");
        var score=new EhdnStatistics(labels).outlier(Map.of("0",45.0,"1",20.0,"2",1.0));
        assertEquals(1.3035780046435619,score.top(),1e-13);assertEquals(Map.of("0",45.0),score.high());
    }
    private static final String PROFILE="""
            {"Counts":{"GCT":{"IrrPairCounts":{"A":4},"RegionsWithIrrAnchors":{"chr1:10-20":{"A":4},"unaligned":{"B":6}}}},
             "Parameters":{"Depths":{"A":20,"B":40}}}
            """;
    @Test void normalizationPrecedesFilteringAndUnalignedCountsTowardBonferroni() throws Exception {
        Path p=file("p.json",PROFILE),m=file("m.tsv","A case x\nB control y\n"),out=root.resolve("out");
        assertEquals(0,run("case-control-locus","--manifest",m.toString(),"--multisample-profile",p.toString(),"--out",out.toString()));
        var result=Files.readAllLines(out.resolve("results.tsv"));assertEquals(2,result.size());
        String[] r=result.get(1).split("\t");assertEquals(2*Double.parseDouble(r[4]),Double.parseDouble(r[5]),1e-15);
        assertEquals("A:8.0",r[6]);assertTrue(Files.readString(out.resolve("summary.tsv")).contains("2\t2\t1\t1\t1\t2"));
    }
    @Test void releaseTargetEndpointsTouchAndZeroDepthFailureIsAtomic() throws Exception {
        Path p=file("p.json",PROFILE.replace(",\"unaligned\":{\"B\":6}","")),m=file("m.tsv","A case x\nB control y\n");
        Path target=file("reg.bed","chr1\t20\t30\n"),out=root.resolve("t");
        assertEquals(0,run("case-control-locus","--manifest",m.toString(),"--multisample-profile",p.toString(),
                  "--target-regions",target.toString(),"--out",out.toString()));
        assertEquals(2,Files.readAllLines(out.resolve("results.tsv")).size());
        Files.writeString(p,PROFILE.replace("\"A\":20","\"A\":0"));
        Path bad=root.resolve("bad");assertEquals(2,run("outlier-motif","--manifest",m.toString(),"--multisample-profile",p.toString(),"--out",bad.toString()));
        assertFalse(Files.exists(bad.resolve("results.tsv")));assertTrue(Files.exists(bad.resolve("WARNINGS.md")));
    }
    @Test void familyOverlapKeepsRepeatedCoordinatesAndExcludesTouchingEdges() throws Exception {
        Path p=file("p","chrom\tstart\tend\tmotif\tpvalue\n16\t20\t30\tCCG\t0.08\n");
        Path b=file("b","16\t15\t28\tA\n16\t15\t28\tB\n16\t30\t40\tC\n");
        Path out=root.resolve("ibd");assertEquals(0,run("intersect-ibd","--candidates",p.toString(),"--segments",b.toString(),"--out",out.toString()));
        var rows=Files.readAllLines(out.resolve("overlaps.tsv"));assertEquals(3,rows.size());
        assertTrue(rows.get(1).endsWith("\tA\t15\t28\t8"));assertTrue(rows.get(2).endsWith("\tB\t15\t28\t8"));
    }
    @Test void benchmarkPreservesInsertionsManyToManyAndBothDenominators() throws Exception {
        Path calls=file("locus.tsv","contig\tstart\tend\tmotif\tnum_anc_irrs\tnorm_num_anc_irrs\thet_str_size\n"+
            "chr1\t20\t25\tGGC\t4\t4\t4\nchr1\t23\t26\tCCG\t4\t4\t4\nchrY\t20\t25\tCCG\t4\t4\t4\n");
        Path truth=file("truth.bed","chr1\t25\t25\tCGG\tinsert\nchr1\t20\t24\tGCC\tother\nchr1\t20\t24\tGCCGCC\tdouble\n");
        Path out=root.resolve("match");
        assertEquals(0,run("match-loci","--loci",calls.toString(),"--truth",truth.toString(),"--window","1","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("3\t2\t2\t3\t2\t4\t1"));
        assertTrue(Files.readString(out.resolve("calls.tsv")).contains("EXCLUDED_CONTIG"));
        assertEquals("AN",EhdnBenchmark.canonical("NT"));
    }
    @Test void originalNullCountsAndEmptyCountsHaveDistinctDispositions() throws Exception {
        Path manifest=file("manifest","A case path1\nB control path2\n");
        String data="{\"Counts\":null,\"Parameters\":{\"Depths\":{\"A\":30,\"B\":30}}}";
        Path profile=file("merged.json",data),skip=root.resolve("skip-null");
        assertEquals(3,run("case-control-locus","--manifest",manifest.toString(),"--multisample-profile",profile.toString(),"--out",skip.toString()));
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("Counts:null"));
        assertFalse(Files.exists(skip.resolve("results.tsv")));
        Files.writeString(profile,data.replace("null","{}"));
        Path empty=root.resolve("empty");
        assertEquals(0,run("case-control-locus","--manifest",manifest.toString(),"--multisample-profile",profile.toString(),"--out",empty.toString()));
        assertEquals(1,Files.readAllLines(empty.resolve("results.tsv")).size());
    }
    @Test void missingInputSkipsWithRecoveryInstruction() {
        Path out=root.resolve("skip");
        assertEquals(3,run("intersect-ibd","--candidates",root.resolve("missing").toString(),"--segments","absent","--out",out.toString()));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));assertFalse(Files.exists(out.resolve("overlaps.tsv")));
    }
}
