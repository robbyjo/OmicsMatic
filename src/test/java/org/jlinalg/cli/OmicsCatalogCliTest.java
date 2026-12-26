/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class OmicsCatalogCliTest {
    private static final Set<String> SINCE_DECEMBER_21 = Set.of("20261221","20261223","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261226","20261226-r2");
    private static final Set<String> SINCE_DECEMBER_23 = Set.of("20261223","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261226","20261226-r2");
    private static final Set<String> SINCE_DECEMBER_24 = Set.of("20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261226","20261226-r2");
    @TempDir Path tmp;
    private Path target;
    private String run(int code, String... filters) throws IOException {
        target = tmp.resolve("result");
        var args = new ArrayList<>(List.of("search","--out",target.toString()));
        args.addAll(List.of(filters));
        var buf = new ByteArrayOutputStream();
        try (var out = new PrintStream(buf,true,StandardCharsets.UTF_8)) {
            assertEquals(code,OmicsCatalogCli.run(args.toArray(String[]::new),out,out),buf.toString());
        }
        return buf.toString(StandardCharsets.UTF_8);
    }

    @ParameterizedTest
    @CsvSource({"20261215,0", "20261220,0", "20261221,1", "20261223,1", "20261224,1", "20261224-r2,1", "20261225,1", "20261225-r2,1", "20261225-r3,1", "20261225-r4,1", "20261225-r5,1", "20261225-r6,1", "20261225-r7,1", "20261225-r8,1", "20261225-r9,1", "20261225-r10,1","20261225-r11,1","20261225-r12,1","20261225-r13,1","20261225-r14,1","20261225-r15,1","20261225-r16,1"})
    void p144MgatkIsADistinctPrimaryObservation(String snapshot, int expected) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","P144","--id","mgatk","--release","0.7.0");
        assertEquals(expected,totals().get("observations"));
        assertEquals(expected,totals().get("labels"));
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(0,totals().get("supplementary_citations"));
        if (expected == 0) return;
        String tools = read("tools.tsv");
        assertTrue(tools.contains("mgatk\tmgatk\tnative-subset-validated\t"));
        assertTrue(tools.contains("/org/jlinalg/cli/MgatkCli.java"));
        String observations = read("observations.tsv");
        for (String term : List.of("P144\tmgatk\t", "m.1227G>A", "body paragraph 51", "PMC12597822.1.xml"))
            assertTrue(observations.contains(term),term);
    }

    @ParameterizedTest
    @ValueSource(strings={"apex","metal"})
    void p212LinksBothToolsToForwardAlleleChecks(String id) throws IOException {
        run(0,"--paper","P212","--id",id);
        String tools = read("tools.tsv");
        assertTrue(tools.contains("apex-qtl frequencies --results signals.tsv --metal primary.tsv"));
        assertTrue(tools.contains("--scope gene"));
        assertTrue(tools.contains("docs/literature/apex/FREQUENCIES.md"));
        assertEquals(2,read("observations.tsv").lines().count());
    }

    @ParameterizedTest
    @ValueSource(strings={"P104","P182","P183","P212","P237"})
    void edgerListsSeparateExpressionFilters(String paper) throws IOException {
        run(0,"--paper",paper,"--id","edger");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("edger-normalize filter --counts"));
        assertTrue(tools.contains("docs/literature/edger-filter.md"));
        assertEquals(2,read("observations.tsv").lines().count());
    }

    @ParameterizedTest
    @ValueSource(strings={"P046","P168","P201"})
    void limmaPointsToAdjustmentAndOriginalModels(String paper) throws IOException {
        run(0,"--paper",paper,"--id","limma");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("limma-tools remove-batch --matrix"));
        assertTrue(tools.contains("docs/literature/limma-batch.md"));
        assertTrue(tools.contains("docs/literature/LIMMA_WORKFLOWS.md"));
        assertEquals(2,read("observations.tsv").lines().count());
    }

    @ParameterizedTest
    @ValueSource(strings={"P013","P046","P049","P220"})
    void deseq2TransformationAndInference(String paper) throws IOException {
        run(0,"--paper",paper,"--id","deseq2");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("deseq2-normalize rlog --counts"));
        assertTrue(tools.contains("docs/literature/deseq2-rlog.md"));
        assertTrue(tools.contains("docs/literature/deseq2-pca.md"));
        assertTrue(tools.contains("deseq2-normalize pca --matrix"));
        assertTrue(tools.contains("docs/literature/DESEQ2_TOOLS.md"));
        assertEquals(2,read("observations.tsv").lines().count());
    }

    @Test void p107UsesPairedCohortsBeforePooling() throws IOException {
        run(0,"--paper","P107","--id","metal");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("metal-native --contrast p107 --estimates pairs.tsv"));
        assertTrue(tools.contains("docs/literature/metal-contrast.md"));
        assertTrue(tools.contains("e43+e44 and e33 within each cohort"));
        assertEquals(2,read("observations.tsv").lines().count());
        assertTrue(read("observations.tsv").contains("inverse-variance fixed effects"));
    }

    @ParameterizedTest
    @ValueSource(strings={"20261215","20261220","20261221","20261223","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16"})
    void p195SeparatesFusionFromVisualization(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","P195");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("umap\tUMAP\tupstream-adapter-validated\t"));
        assertTrue(tools.contains("--metric precomputed --matrix fused/distances.tsv"));
        assertTrue(tools.contains("docs/literature/umap-native.md"));
        boolean current = SINCE_DECEMBER_23.contains(snapshot);
        assertEquals(current,tools.contains("snftool\tSNFtool\tnative-subset-validated\t"));
        var additions = read("observations.tsv").lines().filter(row -> row.contains("\tP195\tsnftool\t")).toList();
        assertEquals(current ? 1 : 0,additions.size());
        if (!current) return;
        assertTrue(tools.contains("/org/jlinalg/cli/SnfCli.java"));
        assertTrue(tools.contains("cell-embed --method snf --views views.tsv --out fused"));
        assertEquals(2,tools.lines().filter(row -> row.contains("docs/literature/snf.md")).count());
        for (String term : List.of("Jaccard", "squared Euclidean", "K = 20", "T = 16",
                "body paragraphs 15–17", "PMC11639096.1.xml"))
            assertTrue(additions.get(0).contains(term),term);
    }

    @ParameterizedTest
    @ValueSource(strings={"20261215","20261220","20261221","20261223","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16"})
    void p032KeepsPathfindRSeparateFromClusterProfiler(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","P032");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("clusterprofiler\t"));
        boolean added = SINCE_DECEMBER_23.contains(snapshot);
        for (var id : List.of("enrichplot", "stringr")) {
            assertEquals(added, tools.contains(id + "\t" + id + "\tnative-subset-validated\t"));
        }
        var scripts = read("observations.tsv").lines()
                .filter(s -> s.contains("Statistical_analyses.zip")).toList();
        assertEquals(added ? 12 : 0, scripts.size());
        if (added) {
            assertTrue(tools.contains("rtracklayer --method gtf --gtf"));
            assertTrue(tools.contains("docs/literature/gtf-import.md"));
            assertEquals(53, totals().get("observations"));
            assertEquals(51, totals().get("paper_tool_pairs"));
            assertEquals(2, scripts.stream().filter(s -> s.contains("\tdeseq2\t") ||
                    s.contains("\trtracklayer\t")).count());
            assertTrue(scripts.stream().anyMatch(s -> s.contains("#L45,L46") && s.contains("MYC_UP.V1_UP")));
            assertTrue(scripts.stream().anyMatch(s -> s.contains("#L145") && s.contains("str_extract")));
            assertTrue(tools.contains("S18 alone cannot reconstruct the plot"));
            assertTrue(tools.contains("--pattern '[^-]+'"));
        }
        assertEquals(added, tools.contains("pathfindr\tpathfindR\tnative-subset-validated\t"));
        var matches = read("observations.tsv").lines().filter(s -> s.contains("\tP032\tpathfindr\t")).toList();
        assertEquals(added ? 1 : 0, matches.size());
        if (!added) return;
        for (String term : List.of("1.6.4", "KEGG", "Reactome", "GO-BP", "body paragraph 53", "PMC11754113.1.xml"))
            assertTrue(matches.get(0).contains(term), term);
        for (String term : List.of("/org/jlinalg/enrichment/PathfindR.java", "enrichment-tools pathfindr",
                "--networks FILE", "--search-jar FILE", "Table S12 covers KEGG only", "docs/literature/pathfindr.md"))
            assertTrue(tools.contains(term), term);
    }

    @Test void heldLabelsListOnlyMatchingPapers() throws IOException {
        String console = run(0,"--paper","P144","--id","maxquant");
        assertTrue(console.contains("skipped.tsv"));
        String[] row = read("skipped.tsv").lines().skip(1).findFirst().orElseThrow().split("\t");
        assertEquals("maxquant",row[0]);
        assertEquals("No validated implementation",row[3]);
        assertEquals("1",row[4]);
        assertEquals("1",row[5]);
        assertEquals("P144",row[6]);
        assertTrue(row[7].contains("Skip the licensed search"));
    }

    @Test void fullSkipListRanksByPapersAndRetainsUserDecisions() throws IOException {
        run(0);
        var lines = read("skipped.tsv").lines().skip(1).toList();
        assertEquals(totals().get("skip_labels"),lines.size());
        assertEquals(18,lines.size());
        assertEquals(62,lines.stream().mapToInt(s -> Integer.parseInt(s.split("\t",-1)[5])).sum());
        assertEquals(51L,lines.stream().flatMap(s -> Arrays.stream(s.split("\t",-1)[6].split(","))).distinct().count());
        assertFalse(lines.stream().anyMatch(s -> s.startsWith("review-rerio\t")));
        assertFalse(lines.stream().anyMatch(s -> s.startsWith("review-medaka\t")));
        assertTrue(lines.stream().anyMatch(s -> s.startsWith("review-longread-umi\t") &&
                s.split("\t",-1)[6].equals("P054")));
        assertTrue(lines.get(0).startsWith("cellranger\tCell Ranger\texcluded-by-user\tExcluded by user\t"));
        assertTrue(lines.get(1).contains("P014,P032,P144,P230"));
        assertTrue(lines.stream().anyMatch(s -> s.startsWith("louper\t") &&
                s.contains("own licensed LoupeR 1.1.4 runtime")));
        assertTrue(read("WARNINGS.md").contains("skipped.tsv"));
    }

    @Test void pendingPublicationIsAnIndependentHold() throws IOException {
        run(0,"--snapshot","20261215","--id","flye");
        assertTrue(read("skipped.tsv").contains("native-subset-validated\tPending publication\t"));
        assertTrue(read("WARNINGS.md").contains("pending publication"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"ukb-loci","no-such-id"})
    void noHoldsStillWriteHeader(String id) throws IOException {
        run(0,"--id",id);
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(List.of("tool_id\ttool\tproject_status\tskip_reason\tmatching_papers\tmatching_uses\tpaper_ids\tnext_step"),
                read("skipped.tsv").lines().toList());
    }

    @ParameterizedTest
    @ValueSource(strings = {"bgzip", "tabix"})
    void arrayCommandScope(String id) throws IOException {
        run(0,"--paper","R047","--id",id);
        String tools = read("tools.tsv");
        assertTrue(tools.contains("ukb-array-index --input sorted.vcf --out NEW"));
        assertTrue(tools.contains("Skip CRAM"));
        assertTrue(tools.contains("native-subset-validated"));
    }

    @ParameterizedTest
    @CsvSource({"sift,20261215", "sift,20261220", "sift,20261221", "sift,20261223", "sift,20261224", "sift,20261224-r2", "sift,20261225", "sift,20261225-r2", "sift,20261225-r3", "sift,20261225-r4", "sift,20261225-r5", "sift,20261225-r6", "sift,20261225-r7", "sift,20261225-r8", "sift,20261225-r9", "sift,20261225-r10","sift,20261225-r11","sift,20261225-r12","sift,20261225-r13","sift,20261225-r14","sift,20261225-r15","sift,20261225-r16",
            "polyphen,20261215", "polyphen,20261220", "polyphen,20261221", "polyphen,20261223", "polyphen,20261224", "polyphen,20261224-r2", "polyphen,20261225", "polyphen,20261225-r2", "polyphen,20261225-r3", "polyphen,20261225-r4", "polyphen,20261225-r5", "polyphen,20261225-r6", "polyphen,20261225-r7", "polyphen,20261225-r8", "polyphen,20261225-r9", "polyphen,20261225-r10","polyphen,20261225-r11","polyphen,20261225-r12","polyphen,20261225-r13","polyphen,20261225-r14","polyphen,20261225-r15","polyphen,20261225-r16",
            "alphamissense,20261215", "alphamissense,20261220", "alphamissense,20261221", "alphamissense,20261223", "alphamissense,20261224", "alphamissense,20261224-r2", "alphamissense,20261225", "alphamissense,20261225-r2", "alphamissense,20261225-r3", "alphamissense,20261225-r4", "alphamissense,20261225-r5", "alphamissense,20261225-r6", "alphamissense,20261225-r7", "alphamissense,20261225-r8", "alphamissense,20261225-r9", "alphamissense,20261225-r10","alphamissense,20261225-r11","alphamissense,20261225-r12","alphamissense,20261225-r13","alphamissense,20261225-r14","alphamissense,20261225-r15","alphamissense,20261225-r16"})
    void precomputedPredictionVotesRespectEdition(String id, String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--id",id);
        boolean current = SINCE_DECEMBER_21.contains(snapshot);
        String tools = read("tools.tsv");
        assertTrue(tools.contains(current ? "\tnative-subset-validated\t" : "\texisting-lookup\t"));
        assertEquals(current, tools.contains("missense-votes tally"));
        assertEquals(current && !id.equals("alphamissense"), tools.contains("missense-votes coast"));
        assertEquals(current, tools.contains("MissenseVotes.java"));
        assertEquals(0, totals().get("skip_labels"));
    }

    @ParameterizedTest
    @ValueSource(strings={"20261215", "20261220", "20261221", "20261223", "20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16"})
    void cytoscapeTermsAreAnEditionSpecificOperation(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--id","cytoscape");
        boolean current = SINCE_DECEMBER_21.contains(snapshot);
        assertEquals(6, totals().get("papers"));
        assertEquals(0, totals().get("skip_labels"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(current ? "\tnative-subset-validated\t" : "\texisting-export\t"));
        assertEquals(current, tools.contains("term-network"));
        assertEquals(current, tools.contains("TermNetwork.java"));
        assertTrue(read("observations.tsv").contains("P098\tcytoscape\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,15", "20261220,16", "20261221,16", "20261223,15", "20261224,15", "20261224-r2,15", "20261225,15", "20261225-r2,15", "20261225-r3,15", "20261225-r4,15", "20261225-r5,15", "20261225-r6,15", "20261225-r7,15", "20261225-r8,15", "20261225-r9,15", "20261225-r10,15","20261225-r11,15","20261225-r12,15","20261225-r13,15","20261225-r14,15","20261225-r15,15","20261225-r16,15"})
    void revelOperationsAreAnEditionSpecificOperation(String snapshot, int papers) throws IOException {
        run(0,"--snapshot",snapshot,"--id","revel");
        boolean current = SINCE_DECEMBER_21.contains(snapshot);
        assertEquals(papers, totals().get("papers"));
        assertEquals(0, totals().get("skip_labels"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(current ? "\tnative-subset-validated\t" : "\texisting-lookup\t"));
        assertEquals(current, tools.contains("revel benchmark"));
        assertEquals(current, tools.contains("RevelAnalysis.java"));
        assertTrue(read("observations.tsv").contains("P103\trevel\t"));
    }

    @ParameterizedTest
    @ValueSource(strings={"20261215", "20261220", "20261221", "20261223", "20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16"})
    void refGeneCommandDependsOnEdition(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--id","annovar");
        boolean current = SINCE_DECEMBER_21.contains(snapshot);
        assertEquals(8, totals().get("papers"));
        assertEquals(0, totals().get("skip_labels"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(current ? "\tnative-subset-validated\t" : "\texisting-adapter\t"));
        assertEquals(current, tools.contains("refgene annotate"));
        assertEquals(current, tools.contains("RefGeneRegions.java"));
        assertTrue(read("observations.tsv").contains("P208\tannovar\t"));
    }

    @ParameterizedTest
    @ValueSource(strings={"20261215", "20261220", "20261221", "20261223", "20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16"})
    void italkIsEditionSpecific(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--id","italk");
        boolean current = SINCE_DECEMBER_21.contains(snapshot);
        assertEquals(1, totals().get("papers"));
        assertEquals(0, totals().get("skip_labels"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(current ? "\tnative-subset-validated\t" : "\texisting-lookup\t"));
        assertEquals(current, tools.contains("italk reference"));
        assertEquals(current, tools.contains("ItalkCli.java"));
        assertTrue(read("observations.tsv").contains("P167\titalk\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,4,false", "20261220,5,false", "20261221,7,true", "20261223,7,true", "20261224,7,true", "20261224-r2,7,true", "20261225,7,true", "20261225-r2,7,true", "20261225-r3,7,true", "20261225-r4,7,true", "20261225-r5,7,true", "20261225-r6,7,true", "20261225-r7,7,true", "20261225-r8,7,true", "20261225-r9,7,true", "20261225-r10,7,true","20261225-r11,7,true","20261225-r12,7,true","20261225-r13,7,true","20261225-r14,7,true","20261225-r15,7,true","20261225-r16,7,true"})
    void gwasCatalogQualificationRespectsSnapshot(String snapshot, int papers, boolean qualified) throws IOException {
        run(0,"--snapshot",snapshot,"--id","review-gwas-catalog");
        assertEquals(papers,totals().get("observations"));
        assertEquals(papers,totals().get("papers"));
        assertEquals(0,totals().get("skip_labels"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(qualified ? "\tnative-subset-validated\t" : "\texisting-lookup\t"));
        for (String term : List.of("GwasCatalogMatch.java", "catalog-match", "\tpublished\t"))
            assertEquals(qualified,tools.contains(term));
        String observations = read("observations.tsv");
        for (String study : List.of("R037", "R041"))
            assertTrue(observations.contains(study + "\treview-gwas-catalog\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,false", "20261220,false", "20261221,true", "20261223,true", "20261224,true", "20261224-r2,true", "20261225,true", "20261225-r2,true", "20261225-r3,true", "20261225-r4,true", "20261225-r5,true", "20261225-r6,true", "20261225-r7,true", "20261225-r8,true", "20261225-r9,true", "20261225-r10,true","20261225-r11,true","20261225-r12,true","20261225-r13,true","20261225-r14,true","20261225-r15,true","20261225-r16,true"})
    void emptyDropsQualificationRespectsSnapshot(String snapshot, boolean qualified) throws IOException {
        run(0,"--snapshot",snapshot,"--id","review-emptydrops");
        assertEquals(1,totals().get("observations"));
        assertEquals(1,totals().get("papers"));
        assertEquals(0,totals().get("skip_labels"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(qualified ? "\tnative-subset-validated\t" : "\texisting-adapter\t"));
        for (String term : List.of("StarSoloEmptyDrops.java", "EmptyDrops_CR", "\tpublished\t"))
            assertEquals(qualified,tools.contains(term));
        assertTrue(read("observations.tsv").contains("R046\treview-emptydrops\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,false", "20261220,true", "20261221,true", "20261223,true", "20261224,true", "20261224-r2,true", "20261225,true", "20261225-r2,true", "20261225-r3,true", "20261225-r4,true", "20261225-r5,true", "20261225-r6,true", "20261225-r7,true", "20261225-r8,true", "20261225-r9,true", "20261225-r10,true","20261225-r11,true","20261225-r12,true","20261225-r13,true","20261225-r14,true","20261225-r15,true","20261225-r16,true"})
    void pgeWorkflowRespectsSnapshot(String snapshot, boolean available) throws IOException {
        run(0,"--snapshot",snapshot,"--id","pge-dlpfc-h5ad");
        assertEquals(2,totals().get("observations"));
        assertEquals(1,totals().get("papers"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(available ? "native-subset-validated" : "study-specific-workflow"));
        for (String term : List.of("Run pge-dlpfc", "PgeDlpfcCli.java", "raw gene alignment"))
            assertEquals(available,tools.contains(term));
        assertTrue(read("observations.tsv").contains("P021\tpge-dlpfc-h5ad\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,false", "20261220,true", "20261221,true", "20261223,true", "20261224,true", "20261224-r2,true", "20261225,true", "20261225-r2,true", "20261225-r3,true", "20261225-r4,true", "20261225-r5,true", "20261225-r6,true", "20261225-r7,true", "20261225-r8,true", "20261225-r9,true", "20261225-r10,true","20261225-r11,true","20261225-r12,true","20261225-r13,true","20261225-r14,true","20261225-r15,true","20261225-r16,true"})
    void hecaWorkflowRespectsSnapshot(String snapshot, boolean available) throws IOException {
        run(0,"--snapshot",snapshot,"--id","review-fgwas-endo-workflow");
        assertEquals(1,totals().get("observations"));
        assertEquals(1,totals().get("papers"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(available ? "native-subset-validated" : "study-specific-workflow"));
        for (String term : List.of("Run heca-fgwas", "HecaFgwasCli.java", "cis-evidence"))
            assertEquals(available,tools.contains(term));
        assertTrue(read("observations.tsv").contains("R004\treview-fgwas-endo-workflow\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,false", "20261220,true", "20261221,true", "20261223,true", "20261224,true", "20261224-r2,true", "20261225,true", "20261225-r2,true", "20261225-r3,true", "20261225-r4,true", "20261225-r5,true", "20261225-r6,true", "20261225-r7,true", "20261225-r8,true", "20261225-r9,true", "20261225-r10,true","20261225-r11,true","20261225-r12,true","20261225-r13,true","20261225-r14,true","20261225-r15,true","20261225-r16,true"})
    void pandasProfilesRespectSnapshot(String snapshot, boolean available) throws IOException {
        run(0,"--snapshot",snapshot,"--id","review-pandas");
        assertEquals(3,totals().get("observations"));
        assertEquals(3,totals().get("papers"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains(available ? "native-subset-validated" : "study-specific-workflow"));
        for (String term : List.of("pandas-tables breakpoints", "pandas-tables atlas", "pandas-tables interpolate",
                "tskibd count-grid", "PandasTablesCli.java")) assertEquals(available,tools.contains(term));
        for (String id : List.of("R046","P011","P209"))
            assertTrue(read("observations.tsv").contains(id + "\treview-pandas\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,0", "20261220,1", "20261221,1", "20261223,1", "20261224,1", "20261224-r2,1", "20261225,1", "20261225-r2,1", "20261225-r3,1", "20261225-r4,1", "20261225-r5,1", "20261225-r6,1", "20261225-r7,1", "20261225-r8,1", "20261225-r9,1", "20261225-r10,1","20261225-r11,1","20261225-r12,1","20261225-r13,1","20261225-r14,1","20261225-r15,1","20261225-r16,1"})
    void ukbCollapsingUsesAggregateStrataSinceDecember20(String snapshot, int expected) throws IOException {
        run(0,"--snapshot",snapshot,"--id","ukb-collapse-meta");
        assertEquals(expected,totals().get("observations"));
        assertEquals(expected,totals().get("papers"));
        assertEquals(0,totals().get("skip_labels"));
        String tools = read("tools.tsv");
        if (expected == 0) {
            assertFalse(tools.contains("ukb-collapse-meta"));
            return;
        }
        assertTrue(tools.contains("native-subset-validated"));
        assertTrue(tools.contains("/org/jlinalg/cli/UkbCollapseMetaCli.java"));
        assertTrue(tools.contains("aggregate strata only"));
        assertTrue(tools.contains("ukb-collapse-meta binary --input TSV --out NEW"));
        assertTrue(tools.contains("ukb-collapse-meta quantitative --input TSV --out NEW"));
        assertTrue(read("observations.tsv").contains("R047\tukb-collapse-meta\t"));
    }

    @Test void svimmerCommandScope() throws IOException {
        run(0,"--paper","R047","--id","svimmer","--edition","0.1");
        assertTrue(read("tools.tsv").contains("svimmer --input files.txt --chromosomes chr20"));
        assertTrue(read("tools.tsv").contains("native-subset-validated"));
        assertTrue(read("observations.tsv").contains("Merged structural variant calls"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void bamqcCommandScope() throws IOException {
        run(0,"--paper","R047","--id","bamqc","--edition","1.0.0");
        assertTrue(read("tools.tsv").contains("bamqc assess"));
        assertTrue(read("tools.tsv").contains("upstream-adapter-validated"));
        assertTrue(read("observations.tsv").contains("Assessed each sequencing lane"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @ParameterizedTest
    @CsvSource({"P042,3.0.0", "P137,2.1.2"})
    void sequenzaEditions(String study,String version) throws IOException {
        run(0,"--id","sequenza","--paper",study,"--edition",version);
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("sequenza fit"));
        assertTrue(read("observations.tsv").contains(version));
    }

    @Test void polysolverSupportsPreparedEvidence() throws IOException {
        run(0,"--id","polysolver","--paper","P137","--edition","1.0");
        assertEquals(2,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("polysolver type"));
        assertTrue(read("tools.tsv").contains("Skip raw reads"));
    }

    @Test void lohhlaSupportsQuantitativeReview() throws IOException {
        run(0,"--paper","P137","--id","lohhla");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("hla-copy estimate"));
        assertTrue(read("tools.tsv").contains("Inspect discordances manually"));
    }

    @Test void readHapsCommandScope() throws IOException {
        run(0,"--paper","R047","--id","read-haps","--edition","g763b74e");
        assertTrue(read("tools.tsv").contains("read-haps --input"));
        assertTrue(read("tools.tsv").contains("native-subset-validated"));
        assertTrue(read("observations.tsv").contains("Reassessed contamination"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @ParameterizedTest
    @CsvSource({"flye,3", "pilon,1", "gtdb-tk,1", "centrimo,1", "winnowmap,1"})
    void publishedResultTools(String label, int count) throws IOException {
        run(0,"--snapshot","20261220","--id",label);
        assertTrue(read("tools.tsv").contains("native-subset-validated"));
        assertEquals(count,Files.readAllLines(target.resolve("observations.tsv")).size()-1);
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void cancerVisionSkipLinksToLocalAudit() throws IOException {
        run(0,"--paper","P042","--id","cancervision");
        String s=read("tools.tsv");
        assertTrue(s.contains("Skip CancerVision execution"));
        assertTrue(s.contains("p042-somatic-qc --input"));
        assertTrue(s.contains("missing"));
        assertEquals(1,totals().get("skip_labels"));
    }

    @ParameterizedTest
    @ValueSource(strings={"review-sas","review-tibco-spotfire-s","review-churchill"})
    void r006AggregateAuditKeepsOriginalToolStatus(String tool) throws IOException {
        run(0,"--paper","R006","--id",tool);
        String tools = read("tools.tsv");
        assertTrue(tools.contains("clone-tracking recurrence-audit --source r006"));
        assertTrue(tools.contains("docs/literature/frequency-audit.md"));
        if (tool.equals("review-churchill")) {
            assertTrue(read("skipped.tsv").contains("Skip Churchill execution"));
            assertTrue(tools.contains("needs-project-review"));
        } else {
            assertTrue(tools.contains("native-subset-validated"));
            assertTrue(tools.contains("statistical packages jointly"));
        }
    }

    @ParameterizedTest
    @ValueSource(strings={"P010","P031","P093","P096"})
    void seuratFeaturesKeepTheReportedUses(String paper) throws IOException {
        run(0,"--id","seurat","--paper",paper);
        String tools = read("tools.tsv");
        assertTrue(tools.contains("seurat-groups vst"));
        assertTrue(tools.contains("seurat-groups integration-features"));
        assertTrue(tools.contains("docs/literature/seurat-groups/features.md"));
        assertEquals(2,read("observations.tsv").lines().count());
    }

    @Test void r006BurdenIsSeparateFromChurchill() throws IOException {
        run(0,"--paper","R006","--id","review-churchill");
        assertTrue(read("tools.tsv").contains("Skip Churchill execution"));
        assertTrue(read("tools.tsv").contains("cna-burden"));
        assertTrue(read("tools.tsv").contains("exome-tmb"));
        assertEquals(1,totals().get("skip_labels"));
    }

    @Test void mutect2PointsToBurden() throws IOException {
        run(0,"--paper","R006","--id","mutect2");
        assertTrue(read("tools.tsv").contains("exome-tmb --input"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void p247RtgComparisonUsesItsOwnRelease() throws IOException {
        run(0,"--paper","P247","--id","rtg-tools","--edition","3.12.1");
        assertTrue(read("observations.tsv").contains("vcfmerge"));
        assertTrue(read("tools.tsv").contains("rtg-merge --rtg-jar"));
        assertTrue(read("tools.tsv").contains("collisions.tsv"));
        assertTrue(read("tools.tsv").contains("Skip if"));
        assertEquals(2,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("rtg-eval --rtg-jar"));
        assertTrue(read("observations.tsv").contains("vcfeval"));
    }

    @Test void r047RtgRoleRemainsUnspecified() throws IOException {
        run(0,"--paper","R047","--id","rtg-tools");
        assertEquals(1,totals().get("observations"));
        assertTrue(read("observations.tsv").contains("3.8.4"));
        assertTrue(read("tools.tsv").contains("without identifying the subcommand"));
    }

    @Test void p247ReportingSummaryGapsAreVisible() throws IOException {
        run(0,"--paper","P247");
        assertTrue(read("observations.tsv").contains("2.26-r1175"));
        assertTrue(read("observations.tsv").contains("vt uniq"));
        assertEquals(23,totals().get("observations"));
        assertEquals(16,totals().get("labels"));
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("vt-prepare --vt PATH"));
    }

    @Test void abiSdsKeepsInstrumentAndExportVersionsDistinct() throws IOException {
        run(0,"--paper","P040","--id","abi_sds","--edition","1.5.1");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String table=read("tools.tsv");
        assertTrue(table.contains("native-subset-validated"));
        assertTrue(table.contains("abi-sds results"));
        assertTrue(table.contains("SDS 1.5.1 execution unavailable"));
        assertTrue(table.contains("Skip if"));
    }

    @Test void tapestriPartialProcessingPreservesOriginalWorkflowWarning() throws IOException {
        run(0,"--id","review-tapestri");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String tools=read("tools.tsv");
        assertTrue(tools.contains("native-subset-validated"));
        assertTrue(tools.contains("tapestri-variants"));
        assertTrue(tools.contains("Skip the original Tapestri FASTQ workflow"));
    }

    @Test void originalTapestriReviewRemainsInOlderEdition() throws IOException {
        december15("--id","review-tapestri");
        assertEquals(1,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("needs-project-review"));
    }

    @Test void isisAlignmentDocumentsScopeAndRequiredInputs() throws IOException {
        run(0,"--id","review-isis");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String tools=read("tools.tsv");
        assertTrue(tools.contains("native-subset-validated"));
        assertTrue(tools.contains("clone-tracking isis"));
        assertTrue(tools.contains("Skip original Isis execution"));
    }

    @Test void originalIsisReviewRemainsInOlderEdition() throws IOException {
        december15("--id","review-isis");
        assertEquals(1,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("needs-project-review"));
    }

    @Test void humanFragmentScoringKeepsOriginalSearchPending() throws IOException {
        run(0,"--id","msfragger");
        assertEquals(3,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String tools=read("tools.tsv");
        assertTrue(tools.contains("human-fragments match"));
        assertTrue(tools.contains("Skip licensed MSFragger"));
        assertTrue(tools.contains("native-subset-validated"));
    }

    @Test void independentLfqLeavesSearchPending() throws IOException {
        run(0,"--id","maxquant");
        assertEquals(4,totals().get("observations"));
        assertEquals(1,totals().get("skip_labels"));
        String tools=read("tools.tsv");
        assertTrue(tools.contains("maxlfq evidence"));
        assertTrue(tools.contains("reporter-quant ibaq-counts"));
        assertTrue(tools.contains("Skip the licensed search"));
    }

    @ParameterizedTest
    @CsvSource({"P014,2.5.1.0,--release", "P144,1.6.14.0,--release",
            "P014,2.5.1.0,--edition", "P144,1.6.14.0,--edition",
            "P032,2.4.7,--release", "P230,2.2.0.0,--release"})
    void reportedMaxQuantReleasesKeepTheLicensedSearchPending(String paper, String version, String option)
            throws IOException {
        run(0,"--paper",paper,"--id","maxquant",option,version);
        assertEquals(1,totals().get("observations"));
        assertEquals(1,totals().get("skip_labels"));
        assertEquals(0,totals().get("supplementary_citations"));
        String row = read("observations.tsv");
        assertTrue(row.contains("\t" + paper + "\tmaxquant\tMaxQuant\t" + version + "\t"));
        assertTrue(row.contains("\tno-supplement\tmissing\t"));
    }

    @ParameterizedTest
    @CsvSource({"P014,2.5.1.0", "P144,1.6.14.0"})
    void previousMaxQuantDescriptionsDoNotSupplyReleaseEvidence(String paper, String version) throws IOException {
        december15("--paper",paper,"--id","maxquant","--release",version);
        assertEquals(0,totals().get("observations"));
        assertTrue(read("WARNINGS.md").contains("No matches"));
    }

    @ParameterizedTest
    @CsvSource({"P014,andromeda,2.5.1.0", "P014,maxdia,2.5.1.0", "P144,andromeda,1.6.14.0"})
    void embeddedModulesDoNotInheritMaxQuantRelease(String paper, String tool, String version) throws IOException {
        run(0,"--paper",paper,"--id",tool,"--release",version);
        assertEquals(0,totals().get("observations"));
        assertEquals(0,totals().get("labels"));
    }

    private static final String LIMMA_RELEASES = "3.58.1 (differential CpGs), 3.50.3 (deconvolution)";

    @ParameterizedTest
    @CsvSource({"20261221,2837,--release,3.46", "20261221,2837,--release,3.63.13",
            "20261221,2837,--edition,3.46", "20261221,2837,--edition,3.63.13",
            "20261223,2826,--release,3.46", "20261223,2826,--release,3.63.13",
            "20261223,2826,--edition,3.46", "20261223,2826,--edition,3.63.13",
            "20261224,2826,--release,3.46", "20261224-r2,2826,--release,3.46", "20261225,2826,--release,3.46", "20261225-r2,2826,--release,3.46", "20261225-r3,2826,--release,3.46", "20261225-r4,2826,--release,3.46", "20261225-r5,2826,--release,3.46", "20261225-r6,2826,--release,3.46", "20261225-r7,2826,--release,3.46", "20261225-r8,2826,--release,3.46", "20261225-r9,2826,--release,3.46", "20261225-r10,2826,--release,3.46","20261225-r11,2826,--release,3.46","20261225-r12,2826,--release,3.46","20261225-r13,2826,--release,3.46","20261225-r14,2826,--release,3.46","20261225-r15,2826,--release,3.46","20261225-r16,2826,--release,3.46", "20261224,2826,--release,3.63.13", "20261224-r2,2826,--release,3.63.13", "20261225,2826,--release,3.63.13", "20261225-r2,2826,--release,3.63.13", "20261225-r3,2826,--release,3.63.13", "20261225-r4,2826,--release,3.63.13", "20261225-r5,2826,--release,3.63.13", "20261225-r6,2826,--release,3.63.13", "20261225-r7,2826,--release,3.63.13", "20261225-r8,2826,--release,3.63.13", "20261225-r9,2826,--release,3.63.13", "20261225-r10,2826,--release,3.63.13","20261225-r11,2826,--release,3.63.13","20261225-r12,2826,--release,3.63.13","20261225-r13,2826,--release,3.63.13","20261225-r14,2826,--release,3.63.13","20261225-r15,2826,--release,3.63.13","20261225-r16,2826,--release,3.63.13",
            "20261224,2826,--edition,3.46", "20261224-r2,2826,--edition,3.46", "20261225,2826,--edition,3.46", "20261225-r2,2826,--edition,3.46", "20261225-r3,2826,--edition,3.46", "20261225-r4,2826,--edition,3.46", "20261225-r5,2826,--edition,3.46", "20261225-r6,2826,--edition,3.46", "20261225-r7,2826,--edition,3.46", "20261225-r8,2826,--edition,3.46", "20261225-r9,2826,--edition,3.46", "20261225-r10,2826,--edition,3.46","20261225-r11,2826,--edition,3.46","20261225-r12,2826,--edition,3.46","20261225-r13,2826,--edition,3.46","20261225-r14,2826,--edition,3.46","20261225-r15,2826,--edition,3.46","20261225-r16,2826,--edition,3.46", "20261224,2826,--edition,3.63.13", "20261224-r2,2826,--edition,3.63.13", "20261225,2826,--edition,3.63.13", "20261225-r2,2826,--edition,3.63.13", "20261225-r3,2826,--edition,3.63.13", "20261225-r4,2826,--edition,3.63.13", "20261225-r5,2826,--edition,3.63.13", "20261225-r6,2826,--edition,3.63.13", "20261225-r7,2826,--edition,3.63.13", "20261225-r8,2826,--edition,3.63.13", "20261225-r9,2826,--edition,3.63.13", "20261225-r10,2826,--edition,3.63.13","20261225-r11,2826,--edition,3.63.13","20261225-r12,2826,--edition,3.63.13","20261225-r13,2826,--edition,3.63.13","20261225-r14,2826,--edition,3.63.13","20261225-r15,2826,--edition,3.63.13","20261225-r16,2826,--edition,3.63.13"})
    void limmaMethodsAndFigureIdentifyOneUse(String snapshot, int number, String option, String version) throws IOException {
        String message = run(0,"--snapshot",snapshot,"--paper","R015","--id","limma",option,version);
        assertEquals(1,totals().get("observations"));
        assertEquals(1,totals().get("supplementary_citations"));
        assertEquals(1,totals().get("different_versions"));
        String row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(number + "\tR015\tlimma\tlimma\t3.46\t"));
        assertTrue(row.contains("https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/\t3.63.13\tpdf\t"
                + "https://pmc-oa-opendata.s3.amazonaws.com/PMC13364706.1/41588_2026_2646_MOESM1_ESM.pdf#page=35"
                + "\tdifferent\t"));
        assertTrue(message.contains("1 observation has different version strings"));
        assertTrue(read("WARNINGS.md").contains("both sources"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,2890", "20261220,2880"})
    void earlierLimmaObservationsRetainMethodsOnly(String snapshot, int row) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","R015","--id","limma");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("supplementary_citations"));
        assertEquals(0,totals().get("different_versions"));
        assertTrue(read("observations.tsv").contains(row + "\tR015\tlimma\tlimma\t3.46\t"));
    }

    @ParameterizedTest
    @ValueSource(strings={"3.58.1","3.50.3"})
    void limmaReleasePreservesBothReportedScopes(String release) throws IOException {
        run(0,"--paper","P086","--id","limma","--release",release);
        assertEquals(1,totals().get("observations"));
        assertTrue(read("observations.tsv").contains("\t" + LIMMA_RELEASES + "\t"));
        assertTrue(read("manifest.yaml").contains("release"));
    }

    @ParameterizedTest
    @ValueSource(strings={"3.58.1","3.50.3",LIMMA_RELEASES})
    void limmaEditionStillRequiresTheWholeField(String edition) throws IOException {
        run(0,"--paper","P086","--id","limma","--edition",edition);
        assertEquals(edition.equals(LIMMA_RELEASES) ? 1 : 0,totals().get("observations"));
    }

    @ParameterizedTest
    @CsvSource({"R038,plink2,2.00a6lm,2,1", "R038,plink2,2.00,0,0",
            "R012,review-metafor,4.6-0,1,1", "R012,review-metafor,4.6,0,0",
            "P186,beagle,4.1,1,0", "P186,beagle,08Jun17.d8b,0,0"})
    void releaseMatchesEitherVersionOnceAndExcludesBuildNotes(String paper, String id, String version,
                                                               int observations, int citations) throws IOException {
        run(0,"--paper",paper,"--id",id,"--release",version);
        assertEquals(observations,totals().get("observations"));
        assertEquals(citations,totals().get("supplementary_citations"));
    }

    @Test void releaseTokensKeepPunctuationAndDoNotSearchInsideDescriptions() {
        String field = "5.59_91.0 (bulk, 1.2; 3 and 4 (nested));v.2.3-beta and 2.00a6LM, 4.6-0; 4.1+7";
        for (String release : List.of("5.59_91.0", "v.2.3-beta", "2.00a6LM", "4.6-0", "4.1+7"))
            assertTrue(OmicsCatalogCli.hasRelease(field,release),release);
        for (String part : List.of("5.59","91.0","2.3-beta","2.00","4.6","4.1","7","1.2","3","4"))
            assertFalse(OmicsCatalogCli.hasRelease(field,part),part);
        for (String fieldWithNotes : List.of("SAIGE 1.2 (implementation)", "1.2 or higher",
                "1(note).2", "1.2 (open", "1.2, 3.4)", "1.2/2.0", ""))
            assertFalse(OmicsCatalogCli.hasRelease(fieldWithNotes,"1.2"),fieldWithNotes);
    }

    @ParameterizedTest
    @ValueSource(strings={"", "unreported", "*", "1.2*", "1..2", ".2", "1.2-", "3.4,3.5",
            "v.", "5 (build 7)", "1/2", "2 and 3", "3.4\n"})
    void rejectInvalidReleaseWithoutCreatingOutput(String invalid) throws IOException {
        String message = run(2,"--release",invalid);
        assertTrue(message.contains("FAIL2") && message.contains("--release"),message);
        assertFalse(Files.exists(target));
    }

    @Test void rejectSimultaneousVersionFilters() throws IOException {
        String message = run(2,"--edition","3.58.1","--release","3.58.1");
        assertTrue(message.contains("FAIL2") && message.contains("--edition") && message.contains("--release"));
        assertFalse(Files.exists(target));
    }

    @Test void explainReleaseAndEditionInHelp() throws IOException {
        String help = run(0,"--help");
        for (String text : List.of("--edition", "--release", "parentheses", "whole primary"))
            assertTrue(help.contains(text),help);
        assertFalse(Files.exists(target));
    }

    @Test void saintqSeparateComparisonUsesSourceSpelling() throws IOException {
        run(0,"--id","saintq","--paper","P029");
        assertTrue(read("tools.tsv").contains("maxLGQ"));
    }

    @Test void noLicensedMaxQuantEvenWithInference() throws IOException {
        run(0,"--paper","P144","--id","maxquant");
        assertEquals(1,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("maxquant-tmt infer"));
        assertTrue(read("tools.tsv").contains("MaxQuant integration remains pending"));
    }

    @Test void andromedaScoreDoesNotEnableLicensedMaxQuant() throws IOException {
        run(0,"--id","andromeda");
        assertEquals(2,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String tools=read("tools.tsv");
        assertTrue(tools.contains("maxquant-tmt score"));
        assertTrue(tools.contains("Skip the licensed search"));
        assertTrue(tools.contains("native-subset-validated"));
    }

    @Test void isablDistinguishesLocalOrchestrationFromHostedExecution() throws IOException {
        run(0,"--paper","P011","--id","isabl");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String table=read("tools.tsv");
        assertTrue(table.contains("native-subset-validated"));
        assertTrue(table.contains("isabl run"));
        assertTrue(table.contains("Hosted execution"));
        assertTrue(table.contains("Skip if"));
    }

    @Test void artIlluminaUsesThePublishedHaplotypeSchedule() throws IOException {
        run(0,"--paper","P247","--id","art-illumina","--edition","2.5.8");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String table=read("tools.tsv");
        assertTrue(table.contains("upstream-adapter-validated"));
        assertTrue(table.contains("art-illumina run --runtime"));
        assertTrue(table.contains("sim_seeds.txt.gz"));
        assertTrue(table.contains("skip simulation"));
        assertTrue(table.contains("art-illumina plan, check and qv"));
    }

    @Test void immuannotHasPinnedReferencesAndNativeOptions() throws IOException {
        run(0,"--paper","P247","--id","immuannot","--edition","e8da19c");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String table=read("tools.tsv");
        assertTrue(table.contains("upstream-adapter-validated"));
        assertTrue(table.contains("immuannot run --runtime"));
        assertTrue(table.contains("HLA 3.55.0 / KIR 2.13.0"));
        assertTrue(table.contains("immuannot convert"));
        assertTrue(table.contains("immuannot compare"));
    }

    @Test void t1kHasAnAdapterAndNativeAnalysisOptions() throws IOException {
        run(0,"--paper","P247","--id","t1k","--edition","1.0.5");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String table=read("tools.tsv");
        assertTrue(table.contains("upstream-adapter-validated"));
        assertTrue(table.contains("t1k run --runtime"));
        assertTrue(table.contains("t1k convert"));
        assertTrue(table.contains("t1k evaluate"));
    }

    @Test void jellyfishReferenceCountsHaveTheirOwnNativeOperation() throws IOException {
        run(0,"--paper","P247","--id","jellyfish","--edition","2.2.10");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String table=read("tools.tsv");
        assertTrue(table.contains("native-subset-validated"));
        assertTrue(table.contains("jellyfish count --reference"));
        assertTrue(table.contains("jellyfish locus"));
        assertTrue(table.contains("off-target"));
    }

    @Test void vtPreparationHasTwoDocumentedUses() throws IOException {
        run(0,"--paper","P247","--id","vt");
        assertEquals(2,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String output=read("tools.tsv");
        assertTrue(output.contains("upstream-adapter-validated"));
        assertTrue(output.contains("Leave 1KGP undecomposed"));
        assertTrue(output.contains("0.57721"));
        assertTrue(read("observations.tsv").contains("vt uniq"));
    }

    @Test void r047DipcallScope() throws IOException {
        run(0,"--paper","R047","--id","dipcall");
        String result=read("tools.tsv");
        assertTrue(result.contains("upstream-adapter-validated"));
        assertTrue(result.contains("dipcall --kit"));
        assertTrue(result.contains("exact command remains unknown"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void r047ClientIsSeparateFromHosting() throws IOException {
        run(0,"--paper","R047","--id","sevenbridges-python");
        String result=read("tools.tsv");
        assertTrue(result.contains("sb-task draft"));
        assertTrue(result.contains("local HTTPS"));
        assertTrue(result.contains("upstream-adapter-validated"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void sevenBridgesHostedSkip() throws IOException {
        run(0,"--paper","R047","--id","seven-bridges-rheo");
        String s=read("tools.tsv");
        assertTrue(s.contains("seven-bridges-qc --input"));
        assertTrue(s.contains("sb-task rheo-check"));
        assertTrue(s.contains("sb-task rheo-validate"));
        assertTrue(s.contains("local HTTPS only"));
        assertTrue(s.contains("Skip hosted execution"));
        assertTrue(s.contains("needs-project-review"));
        assertEquals(1,totals().get("skip_labels"));
    }

    @Test void doradoScope() throws IOException {
        run(0,"--paper","P110","--id","review-dorado","--edition","0.7.2");
        String t=read("tools.tsv");
        for (String s:java.util.List.of("dorado 6ma","R10.4.1","--models","--fasta","upstream-adapter-validated"))
            assertTrue(t.contains(s));
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void rerioSeparate() throws IOException {
        run(0,"--snapshot","20261225-r16","--paper","P110","--id","review-rerio");
        assertTrue(read("skipped.tsv").contains("review-rerio\tRerio\tneeds-project-review\t"));
        String t=read("tools.tsv");
        assertTrue(t.contains("different R10.4.1 batch"));
        assertTrue(t.contains("res_dna_r941_min_modbases-all-context_v001"));
        assertEquals(1,totals().get("skip_labels"));
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261226","20261226-r2"})
    void rerioQualifiesOnlyTheP110Model(String snapshot) throws IOException {
        String console = snapshot.equals("default") ? run(0,"--paper","P110","--id","review-rerio")
                : run(0,"--snapshot",snapshot,"--paper","P110","--id","review-rerio");
        assertTrue(read("manifest.yaml").contains("bundled-" + (snapshot.equals("default") ? "20261226-r2" : snapshot)));
        String tools = read("tools.tsv");
        assertTrue(tools.contains("review-rerio\tRerio\tnative-subset-validated\t1\t1\tpublished\t"),tools);
        assertTrue(tools.contains("src/main/java/org/jlinalg/cli/RerioModel.java"),tools);
        for (String phrase : List.of("P110 model only", "res_dna_r941_min_modbases-all-context_v001",
                "rerio --archive FILE | --download true | --installed DIR --research-use true [--verify-only true] --out NEW",
                "Guppy execution remains skipped", "Guppy 6.5.7", "different R10.4.1 batch", "docs/literature/rerio.md")) {
            assertTrue(tools.contains(phrase),phrase);
            assertTrue(console.contains(phrase),phrase);
        }
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,read("skipped.tsv").lines().count());
        assertEquals(1,totals().get("observations"));
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261226-r2"})
    void medakaQualifiesOnlyModelSupplyAndKeepsTheStudyReleaseUnknown(String snapshot) throws IOException {
        String console = snapshot.equals("default") ? run(0,"--paper","P054","--id","review-medaka")
                : run(0,"--snapshot",snapshot,"--paper","P054","--id","review-medaka");
        assertTrue(read("manifest.yaml").contains("bundled-20261226-r2"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains("review-medaka\tmedaka\tnative-subset-validated\t1\t1\tpublished\t"),tools);
        assertTrue(tools.contains("src/main/java/org/jlinalg/cli/MedakaModel.java"),tools);
        for (String phrase : List.of("P054 model supply only", "r941_min_sup_g507",
                "medaka (--archive FILE | --download true | --installed DIR) [--verify-only true] --out NEW",
                "1.4.4 and 1.12.1", "byte-identical", "software version and exact model bytes are unknown",
                "Skip the study-modified longread_umi workflow", "No consensus run", "docs/literature/medaka.md")) {
            assertTrue(tools.contains(phrase),phrase);
            assertTrue(console.contains(phrase),phrase);
        }
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,read("skipped.tsv").lines().count());
        assertEquals(1,totals().get("observations"));
        assertTrue(read("observations.tsv").contains("\tP054\treview-medaka\tmedaka\t\t"));
    }

    @ParameterizedTest
    @ValueSource(strings={"20261225-r16","20261226","20261226-r2"})
    void statusOnlyUpdateReusesTheReviewedMethodIndex(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","P032","--method","GSEA");
        assertTrue(read("manifest.yaml").contains("bundled-" + snapshot));
        assertTrue(read("manifest.yaml").contains("method_index_snapshot: 20261225-r16"));
        assertEquals(1,totals().get("observations"));
        var rows = read("methods.tsv").lines().skip(1).toList();
        assertEquals(1,rows.size());
        assertTrue(rows.get(0).startsWith("391\tP032\tclusterprofiler\tGSEA\t"),rows.get(0));
    }

    @Test void ccsScope() throws IOException {
        run(0,"--paper","R032","--id","review-ccs","--edition","7.0.0");
        String s=read("tools.tsv");
        assertTrue(s.contains("ccs audit --input"));
        assertTrue(s.contains("instrument"));
        assertTrue(s.contains("6.4.0 for Sequel II only"));
        assertTrue(s.contains("upstream-adapter-validated"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void chromosomeXCommandScope() throws IOException {
        run(0,"--paper","R047","--id","gvcf-sexcheck");
        assertTrue(read("tools.tsv").contains("gvcf-sexcheck --input calls.vcf.gz"));
        assertTrue(read("tools.tsv").contains("native-subset-validated"));
        assertTrue(read("observations.tsv").contains("observed and expected chromosome X heterozygosity"));
        assertEquals(0,totals().get("skip_labels"));
    }

    @Test void bambiCommandScope() throws IOException {
        run(0,"--paper","R047","--id","bambi");
        assertTrue(read("tools.tsv").contains("bambi decode --input"));
        assertTrue(read("tools.tsv").contains("upstream-adapter-validated"));
        assertTrue(read("observations.tsv").contains("Demultiplexed the Sanger main phase"));
        assertEquals(0,totals().get("skip_labels"));
    }

    // Aggregate counts and observation row numbers refer to this specific publication.
    private void december15(String... filters) throws IOException {
        var args = new ArrayList<>(List.of("--snapshot","20261215"));
        args.addAll(List.of(filters));
        run(0,args.toArray(String[]::new));
    }

    private String read(String file) throws IOException {
        return Files.readString(target.resolve(file));
    }

    private Map<String,Integer> totals() throws IOException {
        var m = new HashMap<String,Integer>();
        for (String line : read("summary.tsv").lines().skip(1).toList()) {
            var fields = line.split("\t");
            assertNull(m.put(fields[0],Integer.parseInt(fields[1])));
        }
        return m;
    }

    @Test void quantilePointEstimatesOnly() throws IOException {
        run(0,"--paper","R050","--id","quantreg","--release","5.95");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("score-trend r050"));
        assertTrue(tools.contains("score-trend gls"));
        assertTrue(tools.contains("--scaling paper and zenodo"));
        assertTrue(tools.contains("remain unverified"));
    }

    @Test void loupeRLicense() throws IOException {
        run(0,"--id","louper","--paper","P087");
        assertEquals(1,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("own licensed LoupeR 1.1.4 runtime"));
        assertTrue(read("tools.tsv").contains("loupe-tools prepare"));
        assertTrue(read("tools.tsv").contains("Export validation is pending"));
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261223","20261221","20261220","20261215"})
    void p054GraftmKeepsThePublishedUseSeparateFromThePreparedInputCommand(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--paper","P054","--id","graftm","--release","0.14");
        else run(0,"--snapshot",edition,"--paper","P054","--id","graftm","--release","0.14");
        boolean current=edition.equals("default") || SINCE_DECEMBER_24.contains(edition);
        int row=switch (edition) {
            case "20261215" -> 711;
            case "20261220" -> 701;
            default -> 677;
        };
        assertEquals(Map.of("papers",1,"labels",1,"paper_tool_pairs",1,"observations",1,
                "supplementary_citations",0,"different_versions",0,"skip_labels",current ? 0 : 1),totals());
        String observation=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(observation.startsWith(row+"\tP054\tgraftm\tGraftM\t0.14\t"),observation);
        assertTrue(observation.contains("nitrogen-cycle genes") && observation.contains("Danish"),observation);
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        if (!current) {
            assertTrue(tool.startsWith("graftm\tGraftM\tmissing\t1\t1\t\t-\t"),tool);
            assertFalse(tool.contains("graftm classify") || tool.contains("graftm abundance"),tool);
            assertTrue(read("skipped.tsv").contains("P054"));
            return;
        }
        assertEquals(1,read("skipped.tsv").lines().count());
        assertTrue(tool.startsWith("graftm\tGraftM\tnative-subset-validated\t1\t1\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/GraftMCli.java\t"),tool);
        String action=tool.split("\t",-1)[7];
        for (String term : List.of("graftm classify","GraftM 0.14","classified placement JSON","taxonomy table",
                "Skip classification","graftm abundance","published P054 nitrogen-cycle counts",
                "placement engine","P054 reproduction remains pending","docs/literature/graftm.md"))
            assertTrue(action.contains(term),action);
    }

    @Test void sylphStudy() throws IOException {
        run(0,"--id","sylph","--paper","P054","--edition","0.6.1");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String term : List.of("sylph profile","sylph clusters","0.6.1","WARNINGS.md"))
            assertTrue(read("tools.tsv").contains(term));
    }

    @Test void singlemStudy() throws IOException {
        run(0,"--id","singlem","--paper","P054");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String term : List.of("singlem appraise","singlem recovery","singlem known","0.18.0","WARNINGS.md"))
            assertTrue(read("tools.tsv").contains(term));
    }

    @Test void binchickenProfile() throws IOException {
        run(0,"--id","bin-chicken","--paper","P054","--edition","0.9.6");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String s:List.of("binchicken neighbors","focal sample","ties.tsv"))
            assertTrue(read("tools.tsv").contains(s));
    }

    @Test void covermMean() throws IOException {
        run(0,"--id","coverm","--paper","P054","--edition","0.6.1");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String s:List.of("coverm genome -m mean","coordinate-sorted BAM","covered fraction"))
            assertTrue(read("tools.tsv").contains(s));
    }

    @Test void checkm2Quality() throws IOException {
        run(0,"--id","checkm2","--paper","P054","--edition","1.0.2");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String s:List.of("checkm2 run","checkm2 report","MIMAG"))
            assertTrue(read("tools.tsv").contains(s));
    }

    @Test void barrnapCounts() throws IOException { archaealCounts("barrnap","0.9"); }

    @Test void trnaCounts() throws IOException { archaealCounts("trnascan-se","2.0.9"); }

    private void archaealCounts(String id,String version) throws IOException {
        run(0,"--id",id,"--paper","P054","--edition",version);
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String s:List.of("archaeal-rna run","archaeal-rna count","MAG quality"))
            assertTrue(read("tools.tsv").contains(s));
    }

    @Test void chipZwartScope() throws IOException {
        run(0,"--id","chip-zwart","--paper","P020","--edition","0.1.2");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String s:List.of("chip-zwart run","chip-zwart qc","chip-zwart peaks","UMI"))
            assertTrue(read("tools.tsv").contains(s));
    }

    @Test void hyPhyScope() throws IOException {
        december15("--id","hyphy","--paper","P017","--edition","2.5.14");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        for (String s:List.of("hyphy busted","hyphy summarize","hyphy screen","full precision"))
            assertTrue(read("tools.tsv").contains(s));
    }

    @Test void clapAnalysisScope() throws IOException {
        run(0,"--id","clapanalysis","--paper","P027");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("clapanalysis align"));
        assertTrue(read("tools.tsv").contains("Skip unsupported significance tests"));
        assertTrue(read("tools.tsv").contains("gene filter"));
    }

    @Test void trailmakerHasPartialCoverageAndSeparateMergeEvidence() throws IOException {
        run(0,"--id","trailmaker");
        assertEquals(1,totals().get("observations"));
        assertEquals(0,totals().get("skip_labels"));
        String tools=read("tools.tsv");
        assertTrue(tools.contains("native-subset-validated"));
        assertTrue(tools.contains("splitpipe ranks"));
        assertTrue(tools.contains("Skip original Trailmaker execution"));
    }

    @Test void previousTrailmakerSnapshotStaysPending() throws IOException {
        december15("--id","trailmaker");
        assertEquals(1,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("missing"));
    }

    @Test void p158MergeUsesEightLibraries() throws IOException {
        run(0,"--id","splitpipe","--paper","P158");
        assertEquals(1,totals().get("observations"));
        assertTrue(read("observations.tsv").contains("eight sublibraries"));
        assertTrue(read("observations.tsv").contains("1_runAlignments.sh"));
    }

    @Test void splitPipeScope() throws IOException {
        run(0,"--id","splitpipe","--paper","P085");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("splitpipe dge"));
        assertTrue(read("tools.tsv").contains("Skip raw processing"));
        assertTrue(read("tools.tsv").contains("version is unspecified"));
    }

    @Test void bdRhapsodyScope() throws IOException {
        run(0,"--id","bd-rhapsody","--paper","P051","--edition","1.9.1");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("bd-rhapsody summarize"));
        assertTrue(read("tools.tsv").contains("Skip raw alignment"));
        assertTrue(read("tools.tsv").contains("diagnostic only"));
    }

    @Test void fusionMapVersionUnspecified() throws IOException {
        run(0,"--id","review-fusionmap","--paper","R006");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("fusionmap filter"));
        assertTrue(read("tools.tsv").contains("Skip original caller execution"));
        assertTrue(read("tools.tsv").contains("Mono identifies the runtime only"));
        assertTrue(read("tools.tsv").contains("fusion-reports combine"));
    }

    @Test void fusionCatcherRelease() throws IOException {
        run(0,"--id","review-fusioncatcher","--paper","R006","--edition","0.99.7c");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("fusioncatcher merge"));
        assertTrue(read("tools.tsv").contains("Skip raw discovery"));
        assertTrue(read("tools.tsv").contains("fusion-reports combine"));
    }

    @Test void mapSpliceRelease() throws IOException {
        run(0,"--id","review-mapsplice","--paper","R006","--edition","2.2.1");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("mapsplice annotate"));
        assertTrue(read("tools.tsv").contains("Skip original mapping"));
        assertTrue(read("tools.tsv").contains("fusion-reports combine"));
    }

    @Test void distinctEnFusionUses() throws IOException {
        run(0,"--id","review-enfusion","--paper","R006");
        assertEquals(0,totals().get("skip_labels"));
        for (String s : List.of("fusion-reports combine","fusion-reports published","study-stats enfusion")) {
            assertTrue(read("tools.tsv").contains(s));
        }
    }

    @Test void separateBibliographicVersion() throws IOException {
        run(0,"--paper","P013","--id","seqpattern","--edition","1.16.0");
        assertEquals(1,totals().get("supplementary_citations"));
        assertEquals(0,totals().get("skip_labels"));
        String row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.contains("seqPattern\t\t"));
        assertTrue(row.contains("1.16.0\tjats-reference\thttps://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/#CR92"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"P094", "P160", "P187", "P200"})
    void groupedSeuratRoles(String paper) throws IOException {
        run(0,"--id","seurat","--paper",paper);
        String tools = read("tools.tsv");
        assertTrue(tools.contains("seurat-groups aggregate"));
        assertTrue(tools.contains("seurat-groups heatmap"));
        assertTrue(tools.contains("average for group expression"));
        assertTrue(tools.contains("dotplot"));
    }

    @Test void seuratScoringIsDiscoverableForP167() throws IOException {
        run(0,"--id","seurat","--paper","P167");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("seurat-module --expression DATA.tsv --modules MODULES.tsv"));
        assertTrue(tools.contains("AddModuleScore"));
    }

    @Test void p127RemetaHasAnIndependentCurrentEntry() throws IOException {
        run(0,"--paper","P127");
        assertTrue(read("tools.tsv").contains("remeta merge --htp HTP"));
        assertTrue(read("tools.tsv").contains("susie-tools condition-list"));
        assertTrue(read("observations.tsv").contains("REMETA\t0.9.0"));
    }

    @Test void p234GroupingAndPrincipalComponentsAreDiscoverable() throws IOException {
        run(0,"--id","coloc","--paper","P234");
        assertTrue(read("tools.tsv").contains("coloc-signals groups --gwas GWAS"));
        assertTrue(read("tools.tsv").contains("docs/literature/colocgroups/README.md"));
        assertTrue(read("observations.tsv").contains("Compared principal-component QTL"));
    }

    @Test void regenieXIsDiscoverableForP074() throws IOException {
        run(0,"--id","regenie","--paper","P074");
        assertTrue(read("tools.tsv").contains("LOCO row 23"));
        assertTrue(read("tools.tsv").contains("docs/literature/regenie-x.md"));
        assertTrue(read("tools.tsv").contains("docs/literature/regenie-bgen.md"));
        assertTrue(read("tools.tsv").contains("docs/literature/regenie-nonadditive.md"));
        assertTrue(read("tools.tsv").contains("docs/literature/regenie-qc.md"));
    }

    @Test void ldscSegIsDiscoverableForP162() throws IOException {
        run(0,"--id","ldsc","--paper","P162");
        assertTrue(read("tools.tsv").contains("ldsc-tools h2-cts --scores TSV --counts TSV --tests TSV"));
        assertTrue(read("tools.tsv").contains("docs/literature/ldsc-seg.md"));
    }

    @Test void ldscLiabilityIsDiscoverableForR022() throws IOException {
        run(0,"--id","ldsc","--paper","R022");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("ldsc-tools liability --input TABLE --prevalence TRAITS"));
        assertTrue(tools.contains("docs/literature/ldscliability/README.md"));
    }

    @Test void ldscPreparationIsDiscoverableForP200() throws IOException {
        run(0,"--id","ldsc","--paper","P200");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("ldsc-tools munge --sumstats GWAS --out NEW"));
        assertTrue(tools.contains("--merge-alleles PANEL"));
        assertTrue(tools.contains("complete.sumstats.gz"));
    }

    @Test void plinkClumpReportsAreDiscoverableForP076() throws IOException {
        run(0,"--snapshot","20261220","--id","plink","--paper","P076");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("plink-clump --bfile PANEL --input GWAS --out NEW"));
        assertTrue(tools.contains("--p1 0.01 --p2 0.01 --kb 1000 --r2 0.01"));
        assertTrue(tools.contains("missing-index.tsv"));
    }

    @Test void plinkMetaAnalysisIsDiscoverableForP072() throws IOException {
        run(0,"--id","plink","--paper","P072");
        String tools = read("tools.tsv");
        assertTrue(tools.contains("plink-meta --manifest STUDIES.tsv --profile 1.90b6.21"));
        assertTrue(tools.contains("issues.tsv"));
    }

    @Test void plinkDistinguishesNativeRunsFromTwoDifferentTelomereUses() throws IOException {
        run(0,"--id","plink","--paper","R003");
        assertEquals(2,totals().get("observations"));
        assertEquals(1,totals().get("paper_tool_pairs"));
        String tools = read("tools.tsv");
        assertTrue(tools.contains("plink-tools --task roh"));
        assertTrue(tools.contains("without installing PLINK"));
        String details = read("observations.tsv");
        assertTrue(details.contains("fine-mapping telomere loci"));
        assertTrue(details.contains("Mendelian randomization of protein abundance"));
    }

    @Test void duplicateRemovalHasBothDirectCitations() throws IOException {
        december15("--id","review-samblaster");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(2,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("samblaster remove"));
        String observations=read("observations.tsv");
        assertTrue(observations.lines().anyMatch(s->s.contains("R006\t") && s.contains("samblaster\t0.1.25\t")));
        assertTrue(observations.lines().anyMatch(s->s.contains("P180\t") && s.contains("samblaster\t\t")));
    }

    @ParameterizedTest
    @CsvSource({"cutesv,2.1.1","svim,2.0.0"})
    void findCropSvCallers(String name,String version) throws IOException {
        run(0,"--id","review-"+name,"--paper","P248");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("crop-sv call --caller "+name));
        assertTrue(read("observations.tsv").contains("\t"+version+"\t"));
    }

    @Test void findFlexiDot() throws IOException {
        run(0,"--id","review-flexidot","--paper","R029");
        assertEquals(0,totals().get("skip_labels"));
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("flexidot pair --reference"));
        assertTrue(read("observations.tsv").contains("word size 50"));
    }

    @Test void findMummer() throws IOException {
        december15("--id","review-mummer");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("mummer align"));
        assertEquals(3,totals().get("observations"));
        for (var item : Map.of("P102","4.0.0beta2","P248","4.0").entrySet()) {
            assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains(item.getKey()+"\t")
                    && s.contains("\t"+item.getValue()+"\t")));
        }
    }

    @Test void findSurvivor() throws IOException {
        december15("--id","review-survivor");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("survivor merge"));
        assertEquals(2,totals().get("observations"));
        for (var item : Map.of("P102","1.0.3","P248","1.0.6").entrySet()) {
            assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains(item.getKey()+"\t")
                    && s.contains("\t"+item.getValue()+"\t")));
        }
    }

    @Test void pbsvSelectsTheReportedReleaseForEachPaper() throws IOException {
        december15("--id","review-pbsv");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("pbsv call"));
        assertEquals(3,totals().get("observations"));
        for (var item : Map.of("R029","2.8.0","P248","2.9.0","P214","2.11.0").entrySet()) {
            assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains(item.getKey()+"\t")
                    && s.contains("\t"+item.getValue()+"\t")));
        }
    }

    @ParameterizedTest
    @CsvSource({"svim-asm,call,1.0.3","truvari,bench,4.1.0","vcfbub,filter,0.1.0"})
    void grapeWorkflow(String id,String operation,String version) throws IOException {
        run(0,"--id","review-"+id,"--paper","P109");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("svim-asm "+operation));
        assertTrue(read("observations.tsv").contains("\t"+version+"\t"));
    }

    @org.junit.jupiter.params.ParameterizedTest
    @CsvSource({"meme-chip,P013","dreme,P013","streme,P235"})
    void chipMotifs(String id,String paper) throws IOException {
        run(0,"--id",id);
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("chip-motifs "));
        assertTrue(read("observations.tsv").contains(paper));
    }

    @org.junit.jupiter.params.ParameterizedTest
    @CsvSource({"bwa-meme,P113,1.0.4","mashmap,P164,3.1.1"})
    void mouseMapping(String id,String paper,String version) throws IOException {
        run(0,"--id",id);
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("mouse-mapping "));
        assertTrue(read("observations.tsv").contains(paper));
        assertTrue(read("observations.tsv").contains("\t"+version+"\t"));
    }

    @Test void duplexPipeWorkflow() throws IOException {
        run(0,"--id","duplexpipe");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("duplexpipe run"));
        assertTrue(read("observations.tsv").contains("P036"));
        assertTrue(read("tools.tsv").contains("VEP annotation is separate"));
    }

    @Test void cellOracleWorkflow() throws IOException {
        run(0,"--id","review-celloracle");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("celloracle score"));
        assertTrue(read("observations.tsv").contains("R021"));
        assertTrue(read("tools.tsv").contains("Upstream network inference is separate"));
    }

    @Test void precursorSearchKeepsLicensedEnginePending() throws IOException {
        december15("--id","msfragger");
        assertEquals(1,totals().get("skip_labels"));
        assertEquals(3,totals().get("papers"));
        assertTrue(read("tools.tsv").contains("human-precursors"));
        assertTrue(read("tools.tsv").contains("human-psm count"));
        assertTrue(read("tools.tsv").contains("Skip licensed MSFragger"));
    }

    @Test void maxQuantTmtDoesNotEnableTheLicensedSearch() throws IOException {
        december15("--id","maxquant");
        assertEquals(1,totals().get("skip_labels"));
        assertEquals(4,totals().get("papers"));
        assertTrue(read("tools.tsv").contains("maxquant-tmt aggregate"));
        assertTrue(read("tools.tsv").contains("maxquant-tmt effects"));
        assertTrue(read("tools.tsv").contains("human-psm count"));
        assertTrue(read("tools.tsv").contains("Skip the licensed search"));
    }

    @Test void wheatCalling() throws IOException {
        run(0,"--id","lush-dnaseq");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("lush-dnaseq call"));
        assertTrue(read("observations.tsv").contains("P171"));
        assertTrue(read("tools.tsv").contains("Skip GTX joint genotyping"));
    }

    @Test void shimaoTreeReview() throws IOException {
        run(0,"--id","mtphyl");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("shimao tree"));
        assertTrue(read("observations.tsv").contains("P071"));
        assertTrue(read("tools.tsv").contains("Original mtPhyl 5.003"));
    }

    @Test void seqinrTranscriptSupport() throws IOException {
        run(0,"--id","seqinr");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("seqinr analyze"));
        assertTrue(read("observations.tsv").contains("P223"));
        assertTrue(read("tools.tsv").contains("Historical versions unspecified"));
    }

    @Test void pangenieReleases() throws IOException {
        december15("--id","review-pangenie");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("pangenie genotype"));
        assertTrue(read("observations.tsv").contains("\t3.02\t"));
        assertEquals(2,totals().get("papers"));
        assertTrue(read("observations.tsv").contains("\t2.1.0\t"));
        assertTrue(read("observations.tsv").contains("P247\t"));
    }

    @Test void findPorechop() throws IOException {
        run(0,"--id","review-porechop");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("longread-qc porechop"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("P217\t") && s.contains("Porechop\t0.2.4\t")));
    }

    @Test void findHiFiAdapterFiltWithoutAttributingOurReleaseToThePaper() throws IOException {
        run(0,"--id","hifiadapterfilt");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("longread-qc hifi"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("P068\t") && s.contains("HiFiAdapterFilt\t\t")));
    }

    @Test void findAtlasImportTools() throws IOException {
        run(0,"--id","review-10x-bamtofastq");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("atlas-fastq bam"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("R046\t") && s.contains("10x bamtofastq\t1.3.2\t")));
    }

    @Test void findAtlasSraImport() throws IOException {
        run(0,"--id","review-fastq-dump");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("atlas-fastq sra"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("R046\t") && s.contains("fastq-dump\t2.11.0\t")));
    }

    @Test void findJaffaReporting() throws IOException {
        run(0,"--id","review-jaffa");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("jaffa report"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("R006\t") && s.contains("JAFFA\t1.09\t")));
    }

    @Test void findStainedGlassVisualization() throws IOException {
        run(0,"--id","stainedglass");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("stainedglass plot"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("P171\t") && s.contains("StainedGlass\t0.6\t")));
    }

    @Test void findPretextMapContrast() throws IOException {
        run(0,"--id","pretextmap");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("pretext-map contrast"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("P164\t") && s.contains("PretextMap\t0.1.9\t")));
    }

    @Test void findAlistatWithoutAscribingAnUpstreamVersion() throws IOException {
        december15("--id","alistat");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("alistat summarize"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("P017\t") && s.contains("Alistat\t\t")));
    }

    @Test void findReadQualityThresholds() throws IOException {
        run(0,"--id","review-nanofilt","--edition","2.8.0");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("nanofilt filter --length 800 --maxlength 1800 --quality 10"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("P217\t") && s.contains("NanoFilt\t2.8.0\t")));
    }

    @Test void findHaplotypeCoordinateProjection() throws IOException {
        run(0,"--id","rustybam","--edition","0.1.29");
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("rustybam liftover"));
        assertTrue(read("observations.tsv").lines().anyMatch(s -> s.contains("P235\t") && s.contains("rustybam\t0.1.29\t")));
    }

    @Test void filterByReportedSamblasterVersion() throws IOException {
        run(0,"--id","review-samblaster","--edition","0.1.25");
        assertEquals(1,totals().get("observations"));
        assertTrue(read("observations.tsv").contains("R006\t"));
        assertFalse(read("observations.tsv").contains("P180\t"));
    }

    private void verifyDecember26Transition(Path current, boolean second) throws IOException {
        Path prior = current.resolveSibling(second ? "catalog-20261226" : "catalog-20261225-r16");
        for (String file : List.of("papers.tsv","tool-uses.tsv","version-evidence.tsv"))
            assertEquals(-1L,Files.mismatch(prior.resolve(file),current.resolve(file)),file);
        var before = new HashSet<>(Files.readAllLines(prior.resolve("implementation-status.tsv")));
        var after = new HashSet<>(Files.readAllLines(current.resolve("implementation-status.tsv")));
        String label = second ? "review-medaka\tmedaka" : "review-rerio\tRerio";
        String source = second ? "MedakaModel.java" : "RerioModel.java";
        assertTrue(before.remove(label + "\tneeds-project-review\t1\t1\t\t-"));
        assertTrue(after.remove(label + "\tnative-subset-validated\t1\t1\tpublished\t"
                + "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/" + source));
        assertEquals(before,after);
        var counts = new HashMap<String,Integer>();
        int pairs = 0, uses = 0;
        for (String row : read("tools.tsv").lines().skip(1).toList()) {
            String[] fields = row.split("\t",6);
            counts.merge(fields[2],1,Integer::sum);
            if (fields[2].equals("native-subset-validated") || fields[2].equals("upstream-adapter-validated")) {
                pairs += Integer.parseInt(fields[3]);
                uses += Integer.parseInt(fields[4]);
            }
        }
        assertEquals(second ? 3699 : 3698,pairs);
        assertEquals(second ? 4100 : 4099,uses);
        assertEquals(second ? 955 : 954,counts.get("native-subset-validated") + counts.get("upstream-adapter-validated"));
        assertEquals(second ? 549 : 548,counts.get("native-subset-validated"));
        assertEquals(406,counts.get("upstream-adapter-validated"));
        assertEquals(9,counts.get("missing"));
        assertEquals(second ? 6 : 7,counts.get("needs-project-review"));
        assertEquals(3,counts.get("excluded-by-user"));
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261226-r2","20261226","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261223","20261221","20261220"})
    void rollingSnapshot(String selection) throws Exception {
        String stamp = selection.equals("default") ? "20261226-r2" : selection;
        if (selection.equals("default")) run(0);
        else run(0,"--snapshot",stamp);
        String manifest = read("manifest.yaml");
        assertTrue(manifest.contains("bundled-" + stamp));
        var source = Path.of("docs","literature","catalog-" + stamp);
        for (var file : List.of("papers.tsv","tool-uses.tsv","version-evidence.tsv","implementation-status.tsv")) {
            byte[] bytes = Files.readAllBytes(source.resolve(file));
            var sha = java.security.MessageDigest.getInstance("SHA-256").digest(bytes);
            assertTrue(manifest.contains(file.replace('.','_') + "_sha256: " + HexFormat.of().formatHex(sha)),file);
        }
        var papers = read("papers.tsv").lines().skip(1).toList();
        var totals = totals();
        assertEquals(250,papers.size());
        assertEquals(250,totals.get("papers"));
        assertEquals(Files.readAllLines(source.resolve("tool-uses.tsv")).size()-1,totals.get("observations"));
        assertEquals(Files.readAllLines(source.resolve("version-evidence.tsv")).size()-1,totals.get("supplementary_citations"));
        assertEquals(Files.readAllLines(source.resolve("implementation-status.tsv")).size()-1,totals.get("labels"));
        var last = java.time.LocalDate.parse(stamp.substring(0,8),java.time.format.DateTimeFormatter.BASIC_ISO_DATE);
        var ids = new HashSet<String>();
        for (String row : papers) {
            var fields = row.split("\t",3);
            assertTrue(ids.add(fields[0]),row);
            var date = java.time.LocalDate.parse(fields[1]);
            assertFalse(date.isBefore(last.minusYears(3)) || date.isAfter(last),row);
        }
        var cited = new HashSet<String>();
        read("observations.tsv").lines().skip(1).forEach(line -> cited.add(line.split("\t",3)[1]));
        assertEquals(ids,cited);
        assertTrue(ids.contains("R047"));
        assertFalse(ids.contains("P017"));
        boolean december20 = stamp.equals("20261220");
        for (String id : List.of("P004","P016","P022","P076","P078"))
            assertEquals(december20,ids.contains(id),id);
        for (String id : List.of("R048","R049","R050","R051","R052"))
            assertEquals(!december20,ids.contains(id),id);
        boolean sinceDecember23 = SINCE_DECEMBER_23.contains(stamp);
        assertEquals(!sinceDecember23,ids.contains("P172"));
        assertEquals(sinceDecember23,ids.contains("R053"));
        boolean second = stamp.equals("20261226-r2");
        if (second || stamp.equals("20261226")) {
            assertEquals(Map.of("papers",250,"labels",1066,"paper_tool_pairs",3983,"observations",4409,
                    "supplementary_citations",167,"different_versions",8,"skip_labels",second ? 18 : 19),totals);
            verifyDecember26Transition(source,second);
            return;
        }
        if (sinceDecember23) {
            boolean december24 = SINCE_DECEMBER_24.contains(stamp);
            if (stamp.equals("20261225-r16")) {
                assertEquals(Map.of("papers",250,"labels",1066,"paper_tool_pairs",3983,"observations",4409,
                        "supplementary_citations",167,"different_versions",8,"skip_labels",20),totals());
            } else if (stamp.equals("20261225-r15")) {
                assertEquals(Map.of("papers",250,"labels",1065,"paper_tool_pairs",3982,"observations",4408,
                        "supplementary_citations",167,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r14")) {
                assertEquals(Map.of("papers",250,"labels",1064,"paper_tool_pairs",3981,"observations",4407,
                        "supplementary_citations",167,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r13")) {
                assertEquals(Map.of("papers",250,"labels",1064,"paper_tool_pairs",3980,"observations",4405,
                        "supplementary_citations",167,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r12")) {
                assertEquals(Map.of("papers",250,"labels",1062,"paper_tool_pairs",3977,"observations",4402,
                        "supplementary_citations",164,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r11")) {
                assertEquals(Map.of("papers",250,"labels",1060,"paper_tool_pairs",3975,"observations",4400,
                        "supplementary_citations",163,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r10")) {
                assertEquals(Map.of("papers",250,"labels",1059,"paper_tool_pairs",3972,"observations",4397,
                        "supplementary_citations",163,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r9")) {
                assertEquals(Map.of("papers",250,"labels",1058,"paper_tool_pairs",3970,"observations",4393,
                        "supplementary_citations",160,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r8")) {
                assertEquals(Map.of("papers",250,"labels",1056,"paper_tool_pairs",3968,"observations",4388,
                        "supplementary_citations",160,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r7")) {
                assertEquals(Map.of("papers",250,"labels",1055,"paper_tool_pairs",3964,"observations",4384,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r6")) {
                assertEquals(Map.of("papers",250,"labels",1054,"paper_tool_pairs",3963,"observations",4380,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r5")) {
                assertEquals(Map.of("papers",250,"labels",1052,"paper_tool_pairs",3959,"observations",4374,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r4")) {
                assertEquals(Map.of("papers",250,"labels",1050,"paper_tool_pairs",3957,"observations",4372,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r3")) {
                assertEquals(Map.of("papers",250,"labels",1049,"paper_tool_pairs",3952,"observations",4366,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225-r2")) {
                assertEquals(Map.of("papers",250,"labels",1048,"paper_tool_pairs",3951,"observations",4364,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else if (stamp.equals("20261225")) {
                assertEquals(Map.of("papers",250,"labels",1047,"paper_tool_pairs",3950,"observations",4363,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else if (december24) {
                boolean revised = stamp.equals("20261224-r2");
                assertEquals(Map.of("papers",250,"labels",1046,"paper_tool_pairs",revised ? 3949 : 3945,
                        "observations",revised ? 4362 : 4357,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",20),totals);
            } else {
                assertEquals(Map.of("papers",250,"labels",1043,"paper_tool_pairs",3940,"observations",4352,
                        "supplementary_citations",158,"different_versions",8,"skip_labels",22),totals);
            }
            var prior = Path.of("docs","literature","catalog-20261221","implementation-status.tsv");
            var retained = new HashSet<String>();
            Files.readAllLines(prior).stream().skip(1).forEach(s -> retained.add(s.split("\t",2)[0]));
            assertTrue(retained.add("deepphewas"));
            assertTrue(retained.add("pathfindr"));
            assertTrue(retained.add("enrichplot"));
            assertTrue(retained.add("stringr"));
            assertTrue(retained.add("snftool"));
            assertTrue(retained.add("zen"));
            if (december24) {
                assertTrue(retained.add("aouprs"));
                assertTrue(retained.add("siri"));
                assertTrue(retained.add("maxentscan"));
                if (Set.of("20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("ic10"));
                if (Set.of("20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("genefu"));
                if (Set.of("20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("pubchem"));
                if (Set.of("20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("ipa"));
                if (stamp.equals("20261225-r16")) assertTrue(retained.add("webgestalt"));
                if (Set.of("20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("jtools"));
                if (Set.of("20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) {
                    assertTrue(retained.add("gamm4"));
                    assertTrue(retained.add("ggeffects"));
                }
                if (Set.of("20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) {
                    assertTrue(retained.add("vgam"));
                    assertTrue(retained.add("betareg"));
                }
                if (Set.of("20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("pwr"));
                if (Set.of("20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("paralleldist"));
                if (Set.of("20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) {
                    assertTrue(retained.add("gamlss"));
                    assertTrue(retained.add("gamlss-cens"));
                }
                if (Set.of("20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("psych"));
                if (Set.of("20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) assertTrue(retained.add("nlme"));
                if (Set.of("20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) {
                    assertTrue(retained.add("epismoker"));
                    assertTrue(retained.add("bacon"));
                }
                if (Set.of("20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16").contains(stamp)) {
                    assertTrue(retained.add("kinship2"));
                    assertTrue(retained.add("coxme"));
                }
            }
            var current = new HashSet<String>();
            read("tools.tsv").lines().skip(1).forEach(s -> current.add(s.split("\t",2)[0]));
            assertEquals(retained,current);
        }
    }

    @ParameterizedTest
    @ValueSource(strings={"20261215","20261220","20261221","20261223","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16"})
    void snapshotAndSoftwareVersion(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","R038","--id","plink2","--edition","2.00a6LM");
        assertTrue(read("manifest.yaml").contains("bundled-" + snapshot));
        assertEquals(2,totals().get("observations"));
        assertEquals(1,totals().get("supplementary_citations"));
        assertTrue(read("observations.tsv").contains("\tsupplement-only\t"));
    }

    @ParameterizedTest
    @CsvSource({"20261215,11", "20261220,11", "20261221,11", "20261223,0", "20261224,0", "20261224-r2,0", "20261225,0", "20261225-r2,0", "20261225-r3,0", "20261225-r4,0", "20261225-r5,0", "20261225-r6,0", "20261225-r7,0", "20261225-r8,0", "20261225-r9,0", "20261225-r10,0","20261225-r11,0","20261225-r12,0","20261225-r13,0","20261225-r14,0","20261225-r15,0","20261225-r16,0"})
    void p172RetiresWithAllOfItsUses(String snapshot, int uses) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","P172");
        var totals = totals();
        assertEquals(uses == 0 ? 0 : 1, totals.get("papers"));
        assertEquals(uses, totals.get("observations"));
        assertEquals(uses, totals.get("labels"));
        assertEquals(uses, totals.get("paper_tool_pairs"));
        assertEquals(0, totals.get("supplementary_citations"));
        assertEquals(uses > 0, read("papers.tsv").contains("10.1016/j.ajhg.2023.11.010"));
        assertEquals(uses > 0, read("observations.tsv").contains("P172\trevel\t"));
    }

    @ParameterizedTest
    @ValueSource(strings={"20261215","20261220","20261221","20261223","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16"})
    void r053PreservesDistinctUsesAndUnresolvedTools(String snapshot) throws IOException {
        run(0,"--snapshot",snapshot,"--paper","10.1016/j.ajhg.2025.06.001");
        var totals = totals();
        if (!SINCE_DECEMBER_23.contains(snapshot)) {
            assertEquals(0,totals.get("papers"));
            assertEquals(0,totals.get("observations"));
            assertEquals(0,totals.get("skip_labels"));
            return;
        }
        assertEquals(Map.of("papers",1,"labels",8,"paper_tool_pairs",8,"observations",10,
                "supplementary_citations",0,"different_versions",0,"skip_labels",1),totals);
        String paper = read("papers.tsv");
        assertTrue(paper.contains("R053\t2025-06-23\tAmerican Journal of Human Genetics\tSingle-cell transcriptome-wide"));
        assertTrue(paper.contains("\t40555237\tPMC12256824\t"));
        assertEquals(List.of("twosamplemr","twosamplemr","review-r","coloc","coloc","deepphewas",
                        "seurat","umap","zen","review-locuszoom"),
                read("observations.tsv").lines().skip(1).map(s -> s.split("\t",4)[2]).toList());
        var held = new HashMap<String,String>();
        for (String line : read("skipped.tsv").lines().skip(1).toList()) {
            var fields = line.split("\t",-1);
            assertEquals("R053",fields[6]);
            assertNull(held.put(fields[0],fields[2]));
        }
        assertEquals(Map.of("zen","missing"),held);
        assertTrue(read("tools.tsv").contains("Use phewas deep"));
    }

    @Test void rejectUnknownSnapshot() throws IOException {
        String message = run(2,"--snapshot","20261219");
        assertTrue(message.contains("FAIL2") && message.contains("20261224")
                && message.contains("20261223") && message.contains("20261221")
                && message.contains("20261220") && message.contains("20261215"));
        assertFalse(Files.exists(target));
    }

    @Test void rejectMultipleCatalogSources() throws IOException {
        String message = run(2,"--snapshot","20261215","--catalog",tmp.toString());
        assertTrue(message.contains("FAIL2") && message.contains("--snapshot") && message.contains("--catalog"));
        assertFalse(Files.exists(target));
    }

    @Test void completeDecember15() throws IOException {
        december15();
        assertTrue(read("manifest.yaml").contains("bundled-20261215"));
        assertTrue(read("papers.tsv").contains("P017\t"));
        assertFalse(read("papers.tsv").contains("R047\t"));
        int skipped = 0;
        for (String row : read("tools.tsv").lines().skip(1).toList()) {
            String[] x = row.split("\t",-1);
            if (Set.of("excluded-by-user","missing","needs-project-review").contains(x[2])
                    || x[5].equals("pending publication")) skipped++;
        }
        assertTrue(skipped > 0);
        assertEquals(Map.of("papers",250,"labels",997,"paper_tool_pairs",3823,"observations",4174,
                "supplementary_citations",125,"different_versions",6,"skip_labels",skipped),totals());
        assertEquals(251,read("papers.tsv").lines().count());
        assertEquals(4175,read("observations.tsv").lines().count());
        assertEquals(998,read("tools.tsv").lines().count());
        assertTrue(read("manifest.yaml").contains("papers_tsv_sha256"));
        assertTrue(read("WARNINGS.md").contains("6 observations"));
        assertTrue(read("WARNINGS.md").contains(skipped+" unavailable"));
    }

    @ParameterizedTest
    @CsvSource({"--id,plink,60,62","--tool,PLINK 2,33,34","--id,REGENIE,31,33",
            "--status,excluded-by-user,42,45","--paper,R010,1,27","--paper,r038,1,39",
            "--paper,PMC11549044,1,-1","--paper,https://doi.org/10.1038/s41588-024-01949-7,1,-1"})
    void exact(String option,String value,int papers,int uses) throws IOException {
        december15(option,value);
        assertEquals(papers,totals().get("papers"));
        if (uses >= 0) assertEquals(uses,totals().get("observations"));
        if (option.equals("--paper") && uses < 0) assertTrue(read("papers.tsv").contains("R005\t"));
    }

    @Test void bothEditionsStaySeparate() throws IOException {
        december15("--paper","R010","--id","regenie");
        assertEquals(1,totals().get("paper_tool_pairs"));
        assertEquals(2,totals().get("observations"));
        assertTrue(read("observations.tsv").contains("2823\tR010\tregenie\tREGENIE\t3.2.5"));
        assertTrue(read("observations.tsv").contains("2838\tR010\tregenie\tREGENIE\t3.1.1"));
        assertFalse(Files.exists(target.resolve("WARNINGS.md")));
    }

    @Test void evidenceBeforeFiltering() throws IOException {
        december15("--paper","R038","--tool","PLINK 2","--edition","2.00a6LM");
        assertEquals(2,totals().get("observations"));
        assertEquals(1,totals().get("supplementary_citations"));
        String t = read("observations.tsv");
        assertTrue(t.contains("3313\tR038\tplink2\tPLINK 2\t\t"));
        assertTrue(t.contains("\tsupplement-only\t"));
        assertTrue(t.contains("3430\tR038\tplink2\tPLINK 2\t2.00a6LM\t"));
    }

    @Test void twoSourcesOneObservation() throws IOException {
        run(0,"--paper","R046","--id","deseq2","--edition","1.38.0");
        assertEquals(1,totals().get("observations"));
        assertTrue(read("observations.tsv").contains("\tpdf-visual\t"));
        assertTrue(read("observations.tsv").contains("\tsame\t"));
    }

    @Test void differentEditions() throws IOException {
        String msg = run(0,"--paper","P040","--id","steinbock","--edition","0.16.4");
        assertTrue(msg.contains("1 paper, 1 label, 1 paper-tool pair, 1 observation."));
        assertTrue(msg.contains("1 observation has different version strings"));
        assertEquals(1,totals().get("different_versions"));
        assertTrue(read("observations.tsv").contains("\t0.16.3\t"));
        assertTrue(read("observations.tsv").contains("\t0.16.4\t"));
        assertTrue(read("WARNINGS.md").contains("both sources"));
    }

    @Test void sameName() throws IOException {
        run(0,"--tool","CICERO");
        assertEquals(2,totals().get("labels"));
        assertTrue(read("WARNINGS.md").contains("cicero, review-cicero-fusion"));
    }

    @Test void disambiguate() throws IOException {
        run(0,"--tool","CICERO","--id","review-cicero-fusion");
        assertEquals(1,totals().get("labels"));
        assertTrue(read("observations.tsv").contains("\tR006\t"));
        assertFalse(Files.exists(target.resolve("WARNINGS.md")));
        assertEquals(0,totals().get("skip_labels"));
        assertTrue(read("tools.tsv").contains("cicero-fusion rank"));
        assertTrue(read("tools.tsv").contains("fusion-reports combine"));
        assertTrue(read("tools.tsv").contains("Skip original discovery"));
    }

    @ParameterizedTest
    @CsvSource({"maxquant,MaxQuant integration","cibersort,CIBERSORTX_TOKEN","review-gurobi,GRB_LICENSE_FILE",
            "cellranger,excluded","msfragger,Skip licensed","majiq,MAJIQ_LICENSE_FILE","bclconvert,institutional"})
    void action(String id,String expected) throws IOException {
        String console = run(0,"--id",id);
        assertTrue(console.contains(expected));
        assertTrue(read("tools.tsv").contains(expected));
        assertTrue(console.contains("No study analyses ran"));
    }

    @ParameterizedTest
    @CsvSource({"ice-analysis,P011,EditCo ICE CRISPR Analysis v3.0",
            "deepstarr,P138,study-specific adaptation",
            "review-alphafold-3,R042,AlphaFold Server",
            "review-longread-umi,P054,exact study revision",
            "review-medaka,P054,software version is unspecified"})
    void reviewedSkipIsConsistent(String id, String study, String detail) throws IOException {
        String console = id.equals("review-medaka") ? run(0,"--snapshot","20261226","--id",id)
                : run(0,"--id",id);
        assertEquals(1,totals().get("skip_labels"));
        var line = read("skipped.tsv").lines().skip(1).findFirst().orElseThrow().split("\t",-1);
        assertEquals(id,line[0]);
        assertEquals(study,line[6]);
        String action = line[7];
        assertTrue(action.startsWith("Skip " + study + " execution."));
        assertTrue(action.contains(detail));
        for (String text : List.of(console,read("WARNINGS.md"),read("tools.tsv")))
            assertTrue(text.contains(action),detail);
        assertTrue(console.contains("No study analyses ran"));
    }

    @Test void twoPendingToolsKeepDistinctWarningsInEarlySnapshot() throws IOException {
        run(0,"--snapshot","20261215","--paper","P054","--status","needs-project-review");
        assertEquals(2,totals().get("skip_labels"));
        String warnings = read("WARNINGS.md");
        assertTrue(warnings.contains("exact study revision"));
        assertTrue(warnings.contains("software version is unspecified"));
        assertFalse(warnings.contains("AlphaFold Server"));
    }

    @Test void foreignPaperWithSameLocalIdDoesNotInheritReview() throws IOException {
        var catalog = Files.createDirectory(tmp.resolve("catalog"));
        for (String file : List.of("papers.tsv","tool-uses.tsv","implementation-status.tsv","version-evidence.tsv")) {
            try (var in = getClass().getResourceAsStream("/org/jlinalg/catalog-20261225-r16/" + file)) {
                assertNotNull(in);
                Files.copy(in,catalog.resolve(file));
            }
        }
        var papers = catalog.resolve("papers.tsv");
        String prior = Files.readString(papers);
        String changed = prior.replace("PMC13645644","PMC99999999");
        assertNotEquals(prior,changed);
        Files.writeString(papers,changed);
        run(0,"--id","ice-analysis","--catalog",catalog.toString());
        assertEquals(1,totals().get("skip_labels"));
        assertTrue(read("skipped.tsv").contains("No validated implementation"));
        assertFalse(read("tools.tsv").contains("EditCo ICE"));
        assertFalse(read("WARNINGS.md").contains("EditCo ICE"));
    }

    @Test void searchByTitle() throws IOException {
        run(0,"--search","a cross-population compendium");
        assertEquals(1,totals().get("papers"));
        assertTrue(read("papers.tsv").contains("R040\t"));
    }

    @Test void noResult() throws IOException {
        run(0,"--id","nonexistent-identifier");
        assertEquals(0,totals().get("observations"));
        assertTrue(read("WARNINGS.md").contains("No matches"));
    }

    @Test void missing() throws IOException {
        assertTrue(run(3,"--catalog",tmp.toString()).contains("SKIP3"));
        assertTrue(read("WARNINGS.md").contains("papers.tsv"));
        assertFalse(Files.exists(target.resolve("observations.tsv")));
    }

    @Test void invalidOption() throws IOException {
        assertTrue(run(2,"--paper"," ").contains("FAIL2"));
        assertFalse(Files.exists(target));
    }

    @Test void noOverwrite() throws IOException {
        Files.createDirectory(tmp.resolve("result"));
        Files.writeString(tmp.resolve("result/keep"),"protected");
        assertTrue(run(2).contains("FAIL2"));
        assertEquals("protected",read("keep"));
    }

    @ParameterizedTest
    @ValueSource(strings={"count","duplicate","badHeader","wrongKey","badRow","duplicateVersion","badUtf8","valid"})
    void local(String mode) throws IOException {
        Path catalog = Files.createDirectory(tmp.resolve("tables"));
        for (String name : List.of("papers","tool-uses","implementation-status","version-evidence")) {
            String file = name + ".tsv";
            try (var in = getClass().getResourceAsStream("/org/jlinalg/catalog-20261215/" + file)) {
                assertNotNull(in);
                Files.copy(in,catalog.resolve(file));
            }
        }
        Path paper = catalog.resolve("papers.tsv"), tool = catalog.resolve("implementation-status.tsv");
        Path versions = catalog.resolve("version-evidence.tsv");
        switch (mode) {
            case "count" -> {
                String before = Files.readString(tool);
                String corrupt = before.replace("\t60\t62\t","\t60\t63\t");
                assertTrue(!before.equals(corrupt), "The corrupt-count case must change the catalog");
                Files.writeString(tool, corrupt);
            }
            case "duplicate" -> Files.writeString(paper,Files.readAllLines(paper).get(1)+"\n",StandardOpenOption.APPEND);
            case "badHeader" -> Files.writeString(paper,"wrong\n");
            case "wrongKey" -> Files.writeString(versions,Files.readString(versions).replaceFirst("R038","R010"));
            case "badRow" -> Files.writeString(versions,Files.readString(versions).replaceFirst("3315","0"));
            case "duplicateVersion" -> Files.writeString(versions,Files.readAllLines(versions).get(1)+"\n",
                    StandardOpenOption.APPEND);
            case "badUtf8" -> Files.write(paper,new byte[]{(byte)0xff},StandardOpenOption.APPEND);
            default -> {
                run(0,"--catalog",catalog.toString(),"--id","plink");
                assertTrue(read("manifest.yaml").contains("catalog: local"));
                assertEquals(62,totals().get("observations"));
                return;
            }
        }
        assertTrue(run(2,"--catalog",catalog.toString()).contains("FAIL2"));
        assertTrue(read("WARNINGS.md").contains("FAIL2"));
        assertFalse(Files.exists(target.resolve("tools.tsv")));
    }

    @Test void separatesReleasedFigureCodeFromReportedPlotVersions() throws Exception {
        december15("--id","locuscompare");
        String records=read("observations.tsv");
        assertEquals(8,records.lines().count());
        assertTrue(records.contains("P073") && records.contains("P102"));
        assertTrue(records.contains("0.2.1") && records.contains("Figure5F.R#L45-L66"));
    }

    @Test void indexesSetPlotObservationsAcrossAllFourPapers() throws Exception {
        december15("--id","upsetr");
        String records=read("observations.tsv");
        assertEquals(7,records.lines().count());
        for (String id:List.of("P013","P054","P085","R030")) assertTrue(records.contains(id));
    }

    @Test void separatesCircularPlotVersionAndCode() throws Exception {
        december15("--id","circlize");
        String records=read("observations.tsv");
        assertEquals(5,records.lines().count());
        assertTrue(records.contains("P155") && records.contains("4.4.36"));
        assertTrue(records.contains("0.4.15") && records.contains("Figure5D.R#L89-L95"));
    }

    @Test void indexesAlluvialPlotStudies() throws Exception {
        december15("--id","ggalluvial");
        String records=read("observations.tsv");
        assertEquals(3,records.lines().count());
        assertTrue(records.contains("P086") && records.contains("P165") && records.contains("0.12.5"));
    }

    @Test void identifiesPublishedDplyrJoinsAndReportedVersions() throws Exception {
        december15("--id","dplyr");
        String records=read("observations.tsv");
        assertEquals(9,records.lines().count());
        assertTrue(records.contains("P094") && records.contains("1.1.4"));
        assertTrue(records.contains("R019") && records.contains("plot_stats_across_cell_types.R#L102-L106"));
    }

    @Test void preservesReadrSourceAttribution() throws Exception {
        december15("--id","readr");
        String records=read("observations.tsv");
        assertEquals(2,records.lines().count());
        assertTrue(records.contains("R043") && records.contains("helper_functions.R#L56-L58"));
        assertTrue(records.contains("upstream-adapter-validated"));
    }

    @Test void distinguishesReferenceProjectionFromScoreModels() throws Exception {
        december15("--id","bigsnpr");
        String records=read("observations.tsv");
        assertEquals(5,records.lines().count());
        assertTrue(records.contains("P116") && records.contains("OADP"));
        assertTrue(records.contains("1.12.2") && records.contains("1.9.11"));
    }

    @Test void countsRepeatedSoftwareListOnce() throws Exception {
        december15("--id","bigstatsr");
        String records=read("observations.tsv");
        assertEquals(2,records.lines().count());
        assertTrue(records.contains("P074") && records.contains("1.6.1"));
    }

    @Test void distinguishesMarginalMeansFromModelFitting() throws Exception {
        december15("--id","emmeans");
        String records=read("observations.tsv");
        assertEquals(4,records.lines().count());
        assertTrue(records.contains("P005") && records.contains("Tukey"));
        assertTrue(records.contains("P018") && records.contains("Sidak"));
    }

    @Test void preservesCompactLetterVersion() throws Exception {
        december15("--id","multcompview");
        String records=read("observations.tsv");
        assertEquals(2,records.lines().count());
        assertTrue(records.contains("0.1-10") && records.contains("multcompLetters"));
    }

    @Test void separatesBorutaImplementationsAndStudySettings() throws Exception {
        december15("--id","boruta");
        String first=read("observations.tsv");
        assertEquals(6,first.lines().count());
        assertTrue(first.contains("P168") && first.contains("9.0"));
        assertTrue(first.contains("boruta_feature_selection.R#L11-L43"));
    }

    @Test void indexesPythonSelectionAndReleaseConfiguration() throws Exception {
        december15("--id","borutapy");
        String second=read("observations.tsv");
        assertEquals(4,second.lines().count());
        assertTrue(second.contains("P250") && second.contains("analysis.py#L205-L245"));
        assertTrue(second.contains("publication_config.py#L34-L44"));
    }

    @Test void separatesClassifierEvidenceFromBoostRfe() throws Exception {
        december15("--id","xgboost");
        String records=read("observations.tsv");
        assertEquals(12,records.lines().count());
        assertTrue(records.contains("P023") && records.contains("P083") && records.contains("P250"));
        assertTrue(records.contains("1.7.3") && records.contains("1.7.4"));
        assertTrue(records.contains("analysis.py#L595-L607"));
        assertTrue(records.contains("classifiers.py#L241-L268"));
    }

    @Test void indexesBothReleasedCaretTuningFunctions() throws Exception {
        december15("--id","caret");
        String records=read("observations.tsv");
        assertEquals(5,records.lines().count());
        assertTrue(records.contains("tree_model_binary.R#L37-L64"));
        assertTrue(records.contains("tree_within_platform_corr.R#L29-L55"));
        assertTrue(records.contains("P017") && records.contains("P168"));
    }

    @Test void preservesSeparateForestVersions() throws Exception {
        december15("--id","randomforest");
        String records=read("observations.tsv");
        assertEquals(4,records.lines().count());
        assertTrue(records.contains("4.7-1.2") && records.contains("4.6") && records.contains("P220"));
    }

    @Test void indexesThreeMixedModelFamilies() throws Exception {
        december15("--id","glmmtmb");
        String records=read("observations.tsv");
        assertEquals(6,records.lines().count());
        assertTrue(records.contains("P005") && records.contains("P018") && records.contains("P170"));
        assertTrue(records.contains("Code_Adult_updated.Rmd") && records.contains("Code_Juvenile.Rmd"));
    }

    @Test void retainsBothResidualSimulationCalls() throws Exception {
        december15("--id","dharma");
        String records=read("observations.tsv");
        assertEquals(4,records.lines().count());
        assertTrue(records.contains("MicrogliaMorphologyAnalysis-main/Code_Juvenile.Rmd#L446-L450"));
        assertTrue(records.contains("MicrogliaMorphologyAnalysis-main/Code_Adult_updated.Rmd#L511-L515"));
        assertEquals(2, records.lines().filter(line -> line.contains("17156454")).count());
    }

    @Test void indexesReleasedBootstrapVersionAndBothUses() throws Exception {
        december15("--id","boot");
        String records=read("observations.tsv");
        assertEquals(4,records.lines().count());
        assertTrue(records.contains("P076") && records.contains("P117"));
        assertTrue(records.contains("1.3.25") && records.contains("1.3-28"));
    }

    @Test void indexesAllFourExplicitPerseusUses() throws Exception {
        december15("--id","perseus");
        String records=read("observations.tsv");
        assertEquals(5,records.lines().count());
        for (var id : List.of("P020","P144","P155","P230")) assertTrue(records.contains(id));
        assertTrue(records.contains("1.6.15.0") && records.contains("2.0.11"));
        assertFalse(records.contains("P013"));
    }

    @Test void p073PointsToSeparateFigureAndWorkbookBarChecks() throws IOException {
        run(0,"--paper","P073","--id","ggplot2");
        assertEquals(1,totals().get("observations"));
        var steps=read("tools.tsv");
        assertTrue(steps.contains("ggplot2 render --geom bar --position fill --total-points true"));
        assertTrue(steps.contains("ggplot2/BARS.md"));
        assertTrue(steps.contains("genotype-comparison.md"));
        assertTrue(read("observations.tsv").contains("Box plots"));
    }

    @ParameterizedTest
    @CsvSource({"P192,plink","P203,plink","P019,plink","R039,plink","R039,review-ricopili"})
    void sexCheckKeepsPaperSpecificInputs(String paper,String tool)throws IOException {
        run(0,"--paper",paper,"--id",tool);
        assertEquals(1,totals().get("observations"));
        var text=read("tools.tsv");
        assertTrue(text.contains("plink-tools --task check-sex"));
        assertTrue(text.contains("docs/literature/plink-sexcheck.md"));
        if (tool.equals("plink")) {
            assertTrue(text.contains("GRCh37 --mode ycount"));
            assertTrue(text.contains("--spark-het"));
            assertTrue(text.contains("plate intensities"));
        } else {
            assertTrue(text.contains("ricopili ipsych"));
            assertTrue(text.contains("six-column"));
        }
    }

    @ParameterizedTest
    @CsvSource({"P130,genesis","P191,genesis","R039,review-pc-air","R037,review-pc-air"})
    void pcairKeepsProjectionSeparateFromAssociation(String paper,String tool)throws IOException {
        run(0,"--paper",paper,"--id",tool);
        assertEquals(1,totals().get("observations"));
        var text=read("tools.tsv");
        assertTrue(text.contains("genesis-tools pcair"));
        assertTrue(text.contains("project relatives"));
        assertTrue(text.contains("docs/literature/pcair-native.md"));
        assertTrue(text.contains("separate original"));
    }

    @ParameterizedTest
    @CsvSource({"P249,plink2,plink2","P073,plink,plink1","P191,plink2,plink2"})
    void exactGeneticPcaKeepsTheStudyWeightConvention(String paper,String tool,String profile)throws IOException {
        run(0,"--paper",paper,"--id",tool);
        assertEquals(1,totals().get("observations"));
        var commands=read("tools.tsv");
        assertTrue(commands.contains("plink-tools --task pca --engine native --pca-weights "+profile));
        assertTrue(commands.contains("docs/literature/plink-genetic-pca.md"));
        if(paper.equals("P191")) {
            assertTrue(commands.contains("P191 use --algorithm approx --components 20"));
            assertTrue(commands.contains("docs/literature/plink-approx-pca.md"));
            assertTrue(commands.contains("declared seed"));
        }
    }

    @Test void december24AppendsFiveObservationsWithoutRewritingEarlierRows() throws IOException {
        Path base=Path.of("docs","literature");
        Path prior=base.resolve("catalog-20261223"), current=base.resolve("catalog-20261224");
        var before=Files.readAllLines(prior.resolve("tool-uses.tsv"));
        var after=Files.readAllLines(current.resolve("tool-uses.tsv"));
        assertEquals(before.size()+5,after.size());
        assertEquals(before,after.subList(0,before.size()));
        assertTrue(after.get(before.size()).startsWith("P191\taouprs\tAoUPRS\t\t"));
        assertTrue(after.get(before.size()+1).startsWith("P193\tsiri\tSIRI\t\t"));
        assertTrue(before.stream().anyMatch(s -> s.startsWith("P193\tstar\tSTAR\t2.7.0d\t")));
        assertTrue(after.get(before.size()+2).startsWith("P175\tmaxentscan\tMaxEntScan\t\t"));
        assertTrue(after.get(before.size()+3).startsWith("P193\tmaxentscan\tMaxEntScan\t\t"));
        assertTrue(after.get(before.size()+4).startsWith("P206\tmaxentscan\tMaxEntScan\t\t"));
        var papers=Files.readAllLines(prior.resolve("papers.tsv")).stream().skip(1)
                .map(line -> line.split("\t",2)[0]).toList();
        assertEquals(papers,Files.readAllLines(current.resolve("papers.tsv")).stream().skip(1)
                .map(line -> line.split("\t",2)[0]).toList());
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261223","20261221","20261220","20261215"})
    void p191AoUprsNamesScoringAndCalibrationSeparately(String edition) throws IOException {
        boolean useDefault=edition.equals("default");
        if (useDefault) run(0,"--paper","P191","--id","aouprs");
        else run(0,"--snapshot",edition,"--paper","P191","--id","aouprs");
        String stamp=useDefault ? "20261226-r2" : edition;
        assertTrue(read("manifest.yaml").contains("bundled-"+stamp));
        int count=SINCE_DECEMBER_24.contains(stamp) ? 1 : 0;
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        assertEquals(1,read("skipped.tsv").lines().count());
        if (count==0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        String observation=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(observation.startsWith("4353\tP191\taouprs\tAoUPRS\t\t"),observation);
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("aouprs\tAoUPRS\tnative-subset-validated\t1\t1\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/AouPrsCli.java\t"),tool);
        String action=tool.split("\t",-1)[7];
        assertTrue(action.contains("prs-validation aouprs"),action);
        assertTrue(action.contains("prs-validation calibrate"),action);
        assertTrue(action.contains("docs/literature/aouprs.md"),action);
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261223","20261221","20261220","20261215"})
    void p193SiriDistinguishesIntronMeasurementFromStarAlignment(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--paper","P193","--id","siri");
        else run(0,"--snapshot",edition,"--paper","P193","--id","siri");
        int count=edition.equals("default") || SINCE_DECEMBER_24.contains(edition) ? 1 : 0;
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        assertEquals(1,read("skipped.tsv").lines().count());
        if (count==0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        String row=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith("4354\tP193\tsiri\tSIRI\t\t"),row);
        assertTrue(row.contains("U introns") && row.contains("Ensembl 87"),row);
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("siri\tSIRI\tnative-subset-validated\t1\t1\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/SiriCli.java\t"),tool);
        String action=tool.split("\t",-1)[7];
        for (String term : List.of("study-stats siri","--lib","--anchor","intron.PI.txt","U-only","docs/literature/siri.md"))
            assertTrue(action.contains(term),action);
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261223","20261221","20261220","20261215"})
    void p006VinaPreservesReportedVersionAndSeparatesTheSoftwareCheck(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--paper","P006","--id","autodock","--release","1.1.2");
        else run(0,"--snapshot",edition,"--paper","P006","--id","autodock","--release","1.1.2");
        boolean current=edition.equals("default") || SINCE_DECEMBER_24.contains(edition);
        int row=Set.of("20261215","20261220").contains(edition) ? 61 : 53;
        assertEquals(Map.of("papers",1,"labels",1,"paper_tool_pairs",1,"observations",1,
                "supplementary_citations",0,"different_versions",0,"skip_labels",current ? 0 : 1),totals());
        String observation=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(observation.startsWith(row+"\tP006\tautodock\tAutoDock Vina\t1.1.2\t"),observation);
        assertTrue(observation.contains("TULP3") && observation.contains("lithocholic acid"),observation);
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        if (!current) {
            assertTrue(tool.startsWith("autodock\tAutoDock Vina\tmissing\t1\t1\t\t-\t"),tool);
            assertFalse(tool.contains("vina p006"),tool);
            assertTrue(read("skipped.tsv").contains("P006"));
            return;
        }
        assertEquals(1,read("skipped.tsv").lines().count());
        assertTrue(tool.startsWith("autodock\tAutoDock Vina\tupstream-adapter-validated\t1\t1\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/VinaCli.java\t"),tool);
        String action=tool.split("\t",-1)[7];
        for (String term : List.of("vina p006 --inputs DIR --executable PATH --out NEW","independent Vina 1.1.2",
                "O75386, v6","CID 9903","poses were unavailable","Skip","docs/literature/vina.md"))
            assertTrue(action.contains(term),action);
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261224","20261224-r2","20261225","20261225-r2","20261225-r3","20261225-r4","20261225-r5","20261225-r6","20261225-r7","20261225-r8","20261225-r9","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261223","20261221","20261220","20261215"})
    void maxEntScanHasThreeDirectUsesOnlyInCurrentEdition(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--id","maxentscan");
        else run(0,"--snapshot",edition,"--id","maxentscan");
        int labels=edition.equals("default") || SINCE_DECEMBER_24.contains(edition) ? 1 : 0;
        int n=3*labels;
        assertEquals(Map.of("papers",n,"labels",labels,"paper_tool_pairs",n,"observations",n,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        assertEquals(1,read("skipped.tsv").lines().count());
        if (labels==0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var rows=read("observations.tsv").lines().skip(1).toList();
        assertEquals(3,rows.size());
        assertTrue(rows.get(0).startsWith("4355\tP175\tmaxentscan\tMaxEntScan\t\t") && rows.get(0).contains("VEP"));
        assertTrue(rows.get(1).startsWith("4356\tP193\tmaxentscan\tMaxEntScan\t\t") && rows.get(1).contains("rs2335521"));
        assertTrue(rows.get(2).startsWith("4357\tP206\tmaxentscan\tMaxEntScan\t\t") && rows.get(2).contains("SpliceAI"));
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("maxentscan\tMaxEntScan\tnative-subset-validated\t3\t3\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/MaxEntScanCli.java\t"),tool);
        String action=tool.split("\t",-1)[7];
        for (String term : List.of("study-stats maxentscan","model files","donor","acceptor","docs/literature/maxentscan.md"))
            assertTrue(action.contains(term),action);
    }

    @ParameterizedTest
    @CsvSource({"P191,hail"})
    void p191PreservesTheSeparateScoringAndCalibrationSteps(String paper,String tool)throws IOException {
        run(0,"--paper",paper,"--id",tool);
        assertEquals(1,totals().get("observations"));
        var commands=read("tools.tsv");
        assertTrue(commands.contains("prs-validation calibrate"));
        assertTrue(commands.contains("AoUPRS sums and supplied ancestry PCs"));
        assertTrue(commands.contains("docs/literature/prs-calibration.md"));
    }

    @ParameterizedTest
    @CsvSource({"P130","P168","R042"})
    void kingCandidateReviewIsSeparateFromAutomaticRemoval(String paper)throws IOException {
        run(0,"--paper",paper,"--id","king");
        assertEquals(1,totals().get("observations"));
        var commands=read("tools.tsv");
        assertTrue(commands.contains("study-stats king-cohorts"));
        assertTrue(commands.contains("For P130 use --prefer-group NACC after confirming shared identities"));
        assertTrue(commands.contains("docs/literature/king-cohorts.md"));
    }

    @ParameterizedTest
    @CsvSource({"king","data-table","plink","plink2"})
    void p130WithinAdcChecksHaveExplicitLimits(String id) throws IOException {
        run(0,"--paper","P130","--id",id);
        assertEquals(1,totals().get("observations"));
        var commands=read("tools.tsv");
        assertTrue(commands.contains("study-stats adc-duplicates --source con or --source psam"));
        assertTrue(commands.contains("Never pass script-01b.txt to PLINK"));
        assertTrue(commands.contains("docs/literature/adc-duplicates.md"));
    }

    @org.junit.jupiter.api.Test
    void p130TableExportHasNoImplicitRemoval() throws IOException {
        run(0,"--paper","P130","--id","data-table");
        assertEquals(1,totals().get("observations"));
        assertTrue(read("tools.tsv").contains("king-cohorts --source kin0 to export FID2 and ID2"));
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261225-r9","20261225-r8","20261225-r7","20261225-r6","20261225-r5","20261225-r4","20261225-r3","20261225-r2","20261225","20261224-r2"})
    void p042CopyNumberSubtypingHasAnIndependentRole(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--id","ic10","--paper","P042");
        else run(0,"--snapshot",edition,"--tool","iC10","--paper","PMC12851938");
        int count=edition.equals("20261224-r2") ? 0 : 1;
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        assertEquals(1,read("skipped.tsv").lines().count());
        if (count==0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        String row=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith("4363\tP042\tic10\tiC10\t\t"),row);
        assertTrue(row.contains("log2 copy number ratios") && row.contains("default settings"),row);
        assertTrue(row.contains("Breast cancer subtyping / body paragraph 63"),row);
        assertTrue(row.contains("PMC12851938.1/PMC12851938.1.xml"),row);
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("ic10\tiC10\tupstream-adapter-validated\t1\t1\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/Ic10Cli.java\t"),tool);
        for (String part : List.of("ic10 --cn DATA.tsv --out NEW","docs/literature/ic10.md",
                "Skip if the R packages are unavailable.")) assertTrue(tool.contains(part),tool);
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261225-r9","20261225-r8","20261225-r7","20261225-r6","20261225-r5","20261225-r4","20261225-r3","20261225-r2","20261225"})
    void p042ExpressionSubtypingIsDistinctFromCopyNumber(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--id","genefu","--paper","P042");
        else run(0,"--snapshot",edition,"--paper","PMC12851938","--search","PAM50");
        int count=edition.equals("20261225") ? 0 : 1;
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        if (count==0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        String row=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith("4364\tP042\tgenefu\tgenefu\t\t"),row);
        for (String part : List.of("PAM50","molecular.subtyping","gene expression","duplicates and missing values",
                "Breast cancer subtyping / body paragraph 62","PMC12851938.1/PMC12851938.1.xml"))
            assertTrue(row.contains(part),row);
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("genefu\tgenefu\tnative-subset-validated\t1\t1\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/GenefuCli.java\t"),tool);
        assertTrue(tool.contains("genefu --expression DATA.tsv --model genefu_2.46.0.tar.gz --out NEW"),tool);
        assertTrue(tool.contains("docs/literature/genefu.md"),tool);
        assertFalse(tool.contains("ic10"));
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261225-r9","20261225-r8","20261225-r7","20261225-r6","20261225-r5","20261225-r4","20261225-r3","20261225-r2"})
    void p014PubChemRecordsTwoRolesForOnePair(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--id","pubchem","--paper","P014");
        else run(0,"--snapshot",edition,"--tool","PubChem","--paper","PMC12851940");
        int count=edition.equals("20261225-r2") ? 0 : 1;
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",2*count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        if (count==0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var rows=read("observations.tsv").lines().skip(1).toList();
        assertEquals(2,rows.size());
        for (int i=0;i<2;i++) {
            String row=rows.get(i);
            assertTrue(row.startsWith((4365+i)+"\tP014\tpubchem\tPubChem\t\t"),row);
            assertTrue(row.contains("PMC12851940.1/PMC12851940.1.xml"),row);
        }
        assertTrue(rows.get(0).contains("Metabolomics analysis / body paragraph 71"));
        assertTrue(rows.get(1).contains("Analysis of exogenous metabolites / body paragraph 78"));
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("pubchem\tPubChem\tnative-subset-validated\t1\t2\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/PubChemCli.java\t"),tool);
        for (String part : List.of("pubchem --input DATA.tsv --reference RECORDS --mass monoisotopic --ppm 5 --out NEW",
                "--reference live","--taxonomy true","cannot establish fossil origin","docs/literature/pubchem.md"))
            assertTrue(tool.contains(part),tool);
    }

    @ParameterizedTest
    @CsvSource({"molecular formula,4365","Taxonomy,4366"})
    void pubChemRolesCanBeSearchedSeparately(String phrase, int id) throws IOException {
        run(0,"--id","pubchem","--search",phrase);
        assertEquals(1,totals().get("observations"));
        String row=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(id+"\tP014\tpubchem\t"),row);
        assertTrue(row.contains(phrase),row);
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261225-r9","20261225-r8","20261225-r7","20261225-r6","20261225-r5","20261225-r4","20261225-r3"})
    void ipaHasSixObservationsForFivePapers(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--id","ipa");
        else run(0,"--snapshot",edition,"--tool","Ingenuity Pathway Analysis");
        int count=edition.equals("20261225-r3") ? 0 : 1;
        assertEquals(Map.of("papers",5*count,"labels",count,"paper_tool_pairs",5*count,"observations",6*count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        if (count==0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var rows=read("observations.tsv").lines().skip(1).toList();
        assertEquals(6,rows.size());
        var papers=List.of("P007","P007","P014","P215","P233","P239");
        var versions=List.of("","159584291 (6 May 2026)","","","01-22-01","");
        var roles=List.of("MPRA","fold changes","endogenous mammalian metabolites","CSS cell lines at day 10",
                "activation Z scores","MASLD genes from S-PrediXcan");
        for (int i=0;i<6;i++) {
            String row=rows.get(i);
            assertTrue(row.startsWith((4367+i)+"\t"+papers.get(i)+"\tipa\tIngenuity Pathway Analysis\t"+versions.get(i)+"\t"),row);
            assertTrue(row.contains(roles.get(i)),row);
        }
        String tool=read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("ipa\tIngenuity Pathway Analysis\tnative-subset-validated\t5\t6\tpublished\t"
                +"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/IpaCli.java\t"),tool);
        for (String part : List.of("ipa --input PATHWAYS.tsv --out NEW","summary tables only",
                "No QIAGEN software","knowledge base","original enrichment run","docs/literature/ipa.md"))
            assertTrue(tool.contains(part),tool);
    }

    @ParameterizedTest
    @CsvSource({"P007,--search,MPRA,4367","P007,--release,159584291,4368","P233,--release,01-22-01,4371"})
    void ipaFiltersRespectTheReportedRoleAndRelease(String paper, String option, String term, int id) throws IOException {
        run(0,"--id","ipa","--paper",paper,option,term);
        assertEquals(1,totals().get("observations"));
        String row=read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(id+"\t"+paper+"\tipa\t"),row);
        assertTrue(row.contains(term),row);
    }

    @ParameterizedTest
    @CsvSource({"default,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship",
                "default,coxme,2.2.18.1,4374,lmekin mixed models,age formula",
                "20261225-r9,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship", "20261225-r10,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship","20261225-r11,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship","20261225-r12,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship","20261225-r13,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship","20261225-r14,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship","20261225-r15,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship","20261225-r16,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship",
                "20261225-r8,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship",
                "20261225-r7,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship",
                "20261225-r6,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship",
                "20261225-r5,kinship2,1.9.6,4373,maternal and paternal identifiers,twice kinship",
                "20261225-r9,coxme,2.2.18.1,4374,lmekin mixed models,age formula", "20261225-r10,coxme,2.2.18.1,4374,lmekin mixed models,age formula","20261225-r11,coxme,2.2.18.1,4374,lmekin mixed models,age formula","20261225-r12,coxme,2.2.18.1,4374,lmekin mixed models,age formula","20261225-r13,coxme,2.2.18.1,4374,lmekin mixed models,age formula","20261225-r14,coxme,2.2.18.1,4374,lmekin mixed models,age formula","20261225-r15,coxme,2.2.18.1,4374,lmekin mixed models,age formula","20261225-r16,coxme,2.2.18.1,4374,lmekin mixed models,age formula",
                "20261225-r8,coxme,2.2.18.1,4374,lmekin mixed models,age formula",
                "20261225-r7,coxme,2.2.18.1,4374,lmekin mixed models,age formula",
                "20261225-r6,coxme,2.2.18.1,4374,lmekin mixed models,age formula",
                "20261225-r5,coxme,2.2.18.1,4374,lmekin mixed models,age formula",
                "20261225-r4,kinship2,1.9.6,0,unused,unused",
                "20261225-r4,coxme,2.2.18.1,0,unused,unused"})
    void pedigreeAndMixedModelHaveDistinctRoles(String snapshot, String tool, String version, int id,
                                                  String role, String advice) throws IOException {
        if (snapshot.equals("default")) run(0,"--paper","P173","--id",tool,"--edition",version);
        else run(0,"--snapshot",snapshot,"--paper","P173","--id",tool,"--edition",version);
        int count = id == 0 ? 0 : 1;
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        if (count == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(id+"\tP173\t"+tool+"\t"+tool+"\t"+version+"\t"),row);
        assertTrue(row.contains(role),row);
        assertTrue(row.contains("EWASs of six metabolic traits in GS / body paragraph 12"),row);
        var item = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(item.startsWith(tool+"\t"+tool+"\tnative-subset-validated\t1\t1\tpublished\t"),item);
        for (String part : List.of("/src/main/java/org/jlinalg/cli/FamilyFitCli.java","family-fit --help",
                advice,"docs/literature/family-fit.md")) assertTrue(item.contains(part),item);
    }

    @ParameterizedTest
    @CsvSource({"default,epismoker,EpiSmokEr,EpismokerCli,1,1",
                "default,bacon,bacon,BaconCli,3,5",
                "20261225-r9,epismoker,EpiSmokEr,EpismokerCli,1,1", "20261225-r10,epismoker,EpiSmokEr,EpismokerCli,1,1","20261225-r11,epismoker,EpiSmokEr,EpismokerCli,1,1","20261225-r12,epismoker,EpiSmokEr,EpismokerCli,1,1","20261225-r13,epismoker,EpiSmokEr,EpismokerCli,1,1","20261225-r14,epismoker,EpiSmokEr,EpismokerCli,1,1","20261225-r15,epismoker,EpiSmokEr,EpismokerCli,1,1","20261225-r16,epismoker,EpiSmokEr,EpismokerCli,1,1",
                "20261225-r8,epismoker,EpiSmokEr,EpismokerCli,1,1",
                "20261225-r7,epismoker,EpiSmokEr,EpismokerCli,1,1",
                "20261225-r6,epismoker,EpiSmokEr,EpismokerCli,1,1",
                "20261225-r9,bacon,bacon,BaconCli,3,5", "20261225-r10,bacon,bacon,BaconCli,3,5","20261225-r11,bacon,bacon,BaconCli,3,5","20261225-r12,bacon,bacon,BaconCli,3,5","20261225-r13,bacon,bacon,BaconCli,3,5","20261225-r14,bacon,bacon,BaconCli,3,5","20261225-r15,bacon,bacon,BaconCli,3,5","20261225-r16,bacon,bacon,BaconCli,3,5",
                "20261225-r8,bacon,bacon,BaconCli,3,5",
                "20261225-r7,bacon,bacon,BaconCli,3,5",
                "20261225-r6,bacon,bacon,BaconCli,3,5",
                "20261225-r5,epismoker,EpiSmokEr,EpismokerCli,0,0",
                "20261225-r5,bacon,bacon,BaconCli,0,0"})
    void ewasScoresAndInflationHaveDistinctOperations(String edition, String id, String name,
                                                     String source, int papers, int uses) throws IOException {
        if (edition.equals("default")) run(0,"--id",id);
        else run(0,"--snapshot",edition,"--tool",name);
        assertEquals(Map.of("papers",papers,"labels",uses == 0 ? 0 : 1,"paper_tool_pairs",papers,
                "observations",uses,"supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        if (uses == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith(id+"\t"+name+"\tnative-subset-validated\t"+papers+"\t"+uses+"\tpublished\t"),tool);
        for (String part : List.of("/src/main/java/org/jlinalg/cli/"+source+".java",id+" --help",
                "docs/literature/ewas.md")) assertTrue(tool.contains(part),tool);
        var rows = read("observations.tsv").lines().skip(1).toList();
        assertEquals(uses,rows.size());
        if (id.equals("epismoker")) {
            assertTrue(rows.get(0).startsWith("4375\tP173\tepismoker\tEpiSmokEr\t\t"));
            assertTrue(rows.get(0).contains("SSc weights"));
            assertTrue(rows.get(0).contains("fixed covariate in OSCA"));
            return;
        }
        var ids = List.of("P173","P238","R024","R024","R024");
        var roles = List.of("20 DNA methylation","SpliTWAS and TWAS","polygenic null","precision and recall","110 real traits");
        var paragraphs = List.of(12,35,82,87,92);
        for (int i = 0; i < uses; i++) {
            var row = rows.get(i);
            String release = i == 0 ? "1.18.0" : "";
            assertTrue(row.startsWith((4376+i)+"\t"+ids.get(i)+"\tbacon\tbacon\t"+release+"\t"),row);
            assertTrue(row.contains(roles.get(i)),row);
            assertTrue(row.contains("body paragraph "+paragraphs.get(i)+"\t"),row);
        }
    }

    @ParameterizedTest
    @CsvSource({"--edition,1.18.0,P173,4376","--search,polygenic null,R024,4378",
                "--search,precision and recall,R024,4379","--search,110 real traits,R024,4380"})
    void baconSearchDistinguishesReleasesAndRepeatedStudyRoles(String option, String term, String paper, int id)
            throws IOException {
        run(0,"--id","bacon",option,term);
        assertEquals(1,totals().get("observations"));
        var row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(id+"\t"+paper+"\tbacon\tbacon\t"),row);
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261225-r9","20261225-r8","20261225-r7","20261225-r6"})
    void p155NlmeSeparatesMethodsFromThreeMouseFits(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--id","nlme");
        else run(0,"--snapshot",edition,"--tool","nlme");
        int n = edition.equals("20261225-r6") ? 0 : 1;
        assertEquals(Map.of("papers",n,"labels",n,"paper_tool_pairs",n,"observations",4*n,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        if (n == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("nlme\tnlme\tnative-subset-validated\t1\t4\tpublished\t"),tool);
        for (String part : List.of("/src/main/java/org/jlinalg/cli/NlmeCli.java","nlme --help",
                "different figure labels","iterative bootstrap","lag selection","docs/literature/longitudinal.md"))
            assertTrue(tool.contains(part),tool);
        var rows = read("observations.tsv").lines().skip(1).toList();
        var sections = List.of("Methods / Statistical analysis / Growth curves / body paragraph 60",
                "Fig2f.r#L25,L75-L76","Fig3g.r#L26","Fig4a.r#L25-L32");
        var roles = List.of("2c and 4e","likelihood-ratio test","correlated random intercept","random slope only");
        for (int i=0; i<4; i++) {
            var row = rows.get(i);
            assertTrue(row.startsWith((4381+i)+"\tP155\tnlme\tnlme\t\t"),row);
            assertTrue(row.contains(roles.get(i)),row);
            String evidence = i == 0 ? "article" : "released analysis code";
            assertTrue(row.contains("\t"+evidence+"\t"+sections.get(i)+"\t"),row);
        }
    }

    @ParameterizedTest
    @CsvSource({"left truncation,4381","Fig2f,4382","Fig3g,4383","Fig4a,4384"})
    void p155SearchKeepsArticleLabelsSeparateFromCode(String term, int id) throws IOException {
        run(0,"--paper","P155","--id","nlme","--search",term);
        assertEquals(1,totals().get("observations"));
        var row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(id+"\tP155\tnlme\t"),row);
    }

    @ParameterizedTest
    @ValueSource(strings={"default","20261225-r10","20261225-r11","20261225-r12","20261225-r13","20261225-r14","20261225-r15","20261225-r16","20261225-r9","20261225-r8","20261225-r7"})
    void psychPreservesArticleAndReportingFormVersions(String edition) throws IOException {
        if (edition.equals("default")) run(0,"--id","psych");
        else run(0,"--snapshot",edition,"--tool","psych");
        int n = edition.equals("20261225-r7") ? 0 : 1;
        assertEquals(Map.of("papers",4*n,"labels",n,"paper_tool_pairs",4*n,"observations",4*n,
                "supplementary_citations",2*n,"different_versions",0,"skip_labels",0),totals());
        if (n == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("psych\tpsych\tnative-subset-validated\t4\t4\tpublished\t"),tool);
        for (String part : List.of("/src/main/java/org/jlinalg/cli/PsychCli.java","psych kmo","psych fa",
                "psych mediate","psych polychoric","docs/literature/psych.md")) assertTrue(tool.contains(part),tool);
        var rows = read("observations.tsv").lines().skip(1).toList();
        var papers = List.of("P024","P130","P131","P150");
        var roles = List.of("Cross-checked mediation","polychoric","oblimin","KMO");
        var paragraphs = List.of(95,73,44,57);
        for (int i=0; i<4; i++) {
            var row = rows.get(i);
            assertTrue(row.startsWith((4385+i)+"\t"+papers.get(i)+"\tpsych\tpsych\t"+(i==3 ? "2.1.9" : "")+"\t"),row);
            assertTrue(row.contains(roles.get(i)),row);
            assertTrue(row.contains("body paragraph "+paragraphs.get(i)+"\t"),row);
        }
        assertTrue(rows.get(0).contains("\tno-supplement\t"));
        assertTrue(rows.get(1).contains("\t2.3.3\tpdf-visual\t"));
        assertTrue(rows.get(1).contains("41588_2024_1939_MOESM2_ESM.pdf#page=2\tsupplement-only\t"));
        assertTrue(rows.get(2).contains("\t2.4.6.26\tpdf-visual\t"));
        assertTrue(rows.get(2).contains("41588_2026_2735_MOESM2_ESM.pdf#page=1\tsupplement-only\t"));
        assertTrue(rows.get(3).contains("\tno-supplement\t"));
    }

    @ParameterizedTest
    @CsvSource({"--release,2.3.3,P130,4386","--edition,2.3.3,P130,4386",
                "--release,2.4.6.26,P131,4387","--edition,2.4.6.26,P131,4387",
                "--release,2.1.9,P150,4388","--search,645 participants,P024,4385"})
    void psychFiltersMatchEachStudyOnce(String option, String term, String paper, int id) throws IOException {
        run(0,"--id","psych",option,term);
        assertEquals(1,totals().get("observations"));
        assertTrue(read("observations.tsv").lines().skip(1).findFirst().orElseThrow()
                .startsWith(id+"\t"+paper+"\tpsych\tpsych\t"));
    }

    @ParameterizedTest
    @CsvSource({"default,2","20261225-r14,2","20261225-r15,2","20261225-r16,2","20261225-r13,0"})
    void p051DensityHasTwoRolesAndOnePaperToolPair(String edition, int count) throws IOException {
        if (edition.equals("default")) run(0,"--paper","P051","--id","review-mass");
        else run(0,"--snapshot",edition,"--paper","P051","--id","review-mass");
        int papers = count == 0 ? 0 : 1;
        assertEquals(Map.of("papers",papers,"labels",papers,"paper_tool_pairs",papers,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        var rows = read("observations.tsv").lines().skip(1).toList();
        assertEquals(count,rows.size());
        if (count == 0) return;
        for (int i=0;i<2;i++) {
            String row = rows.get(i);
            assertTrue(row.startsWith((4406+i)+"\tP051\treview-mass\tMASS\t7.3.61\t"),row);
            assertTrue(row.contains("\tno-supplement\t") && row.contains("Grid-to-point assignment"),row);
        }
        assertTrue(rows.get(0).contains("body paragraphs 91 and 92") && rows.get(0).contains("approximately 85%"));
        assertTrue(rows.get(1).contains("body paragraph 117") && rows.get(1).contains("strictly above the 80th percentile"));
        String tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        for (String phrase : List.of("mass-kde2d --input","--profile display|core","--assign nearest|bilinear",
                "explicit assignment","q15 ties unspecified","docs/literature/mass-kde2d.md","study-regression polr"))
            assertTrue(tool.contains(phrase),tool);
    }

    @ParameterizedTest
    @CsvSource({"7.3.61,2","7.3-61,0","7.3-60,0"})
    void p051DensityKeepsTheArticleVersion(String version, int count) throws IOException {
        run(0,"--paper","P051","--id","review-mass","--release",version);
        assertEquals(count,totals().get("observations"));
    }

    @ParameterizedTest
    @CsvSource({"default,1","20261225-r16,1","20261225-r15,0"})
    void webGestaltIdentifiesTheP020ProteomicsProvider(String edition, int count) throws IOException {
        if (edition.equals("default")) run(0,"--paper","P020","--id","webgestalt");
        else run(0,"--snapshot",edition,"--paper","P020","--id","webgestalt");
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        var rows = read("observations.tsv").lines().skip(1).toList();
        assertEquals(count,rows.size());
        if (count == 0) return;
        String row = rows.get(0);
        assertTrue(row.startsWith("4409\tP020\twebgestalt\tWebGestalt\t\t"),row);
        for (String phrase : List.of("\tno-supplement\t","Methods / Proteomics / body paragraph 46",
                "community-contributed Hallmarks","multiplied signed log2 fold change by the P value",
                "also indexed under GSEA","PMC12823405.1.xml"))
            assertTrue(row.contains(phrase),row);
        String tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("webgestalt\tWebGestalt\tnative-subset-validated\t1\t1\tpublished\t"),tool);
        for (String phrase : List.of("WebGestalt.java","perseus webgestalt --input ranks.tsv --gmt sets.gmt",
                "--engine webgestaltr --rscript PATH","Skip historical reproduction","perseus/webgestalt.md"))
            assertTrue(tool.contains(phrase),tool);
    }

    @Test
    void p020MethodStillDescribesBothProviders() throws IOException {
        run(0,"--paper","P020","--id","gsea");
        assertEquals(1,totals().get("observations"));
        String row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith("244\tP020\tgsea\tGSEA\t\t"),row);
        assertTrue(row.contains("WebGestalt proteomic") && row.contains("clusterProfiler 3.18.1"),row);
    }

    @ParameterizedTest
    @ValueSource(strings={"3.18.1","1.0.1"})
    void p020WebGestaltInheritsNeitherClusterProfilerNorAdapterRelease(String version) throws IOException {
        run(0,"--paper","P020","--id","webgestalt","--release",version);
        assertEquals(0,totals().get("observations"));
    }

    @ParameterizedTest
    @CsvSource({"default,1","20261225-r15,1","20261225-r16,1","20261225-r14,0"})
    void p137FigureSelectionsBelongToOneJtoolsUse(String edition, int count) throws IOException {
        if (edition.equals("default")) run(0,"--paper","P137","--id","jtools");
        else run(0,"--snapshot",edition,"--paper","P137","--id","jtools");
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        var rows = read("observations.tsv").lines().skip(1).toList();
        assertEquals(count,rows.size());
        if (count == 0) return;
        String row = rows.get(0);
        assertTrue(row.startsWith("4408\tP137\tjtools\tjtools\t\t"),row);
        for (String phrase : List.of("\tno-supplement\t","body paragraph 84","plot_summs","Figure 5a,b",
                "smallest and largest patient coefficients","Extended Data Figure 10","10a also omitted sample type"))
            assertTrue(row.contains(phrase),row);
        String tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("jtools\tjtools\tnative-subset-validated\t1\t1\tpublished\t"),tool);
        for (String phrase : List.of("JtoolsCli.java","jtools plot-summs --input","--profile wgs|ffpe",
                "--view range|main|full","same Patient (min/max) label","custom term list","not a preset"))
            assertTrue(tool.contains(phrase),tool);
    }

    @Test
    void p137RuntimeIsNotTheJtoolsRelease() throws IOException {
        run(0,"--paper","P137","--id","jtools","--release","4.4.2");
        assertEquals(0,totals().get("observations"));
    }

    @ParameterizedTest
    @CsvSource({"review-mass,7.3-60,4403,56,neuropathological staging",
            "gamm4,0.2-6,4404,57,k=5 and ancestry adjustment",
            "ggeffects,2.0.0,4405,57,95% confidence intervals"})
    void p128OrderedAndTrajectoryUsesHaveSeparateEvidence(String id, String version, int index,
            int paragraph, String detail) throws IOException {
        run(0,"--paper","P128","--id",id,"--release",version);
        assertEquals(Map.of("papers",1,"labels",1,"paper_tool_pairs",1,"observations",1,
                "supplementary_citations",1,"different_versions",0,"skip_labels",0),totals());
        String row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(index+"\tP128\t"+id+"\t"),row);
        assertTrue(row.contains(detail) && row.contains("body paragraph "+paragraph+"\t"),row);
        assertTrue(row.contains("\t"+version+"\tauthor-code\thttps://zenodo.org/records/20818015/files/README.md\tsame\t"),row);
        String tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.contains("docs/literature/ordered-trajectories.md"),tool);
        if (id.equals("review-mass")) {
            assertTrue(tool.contains("native-subset-validated") && tool.contains("study-regression polr"),tool);
        } else {
            for (String phrase : List.of("upstream-adapter-validated","StudyTrajectory.java",
                    "study-regression trajectory","k=5 with ancestry","k=4 without ancestry","Skip if R"))
                assertTrue(tool.contains(phrase),tool);
        }
    }

    @ParameterizedTest
    @CsvSource({"review-mass","gamm4","ggeffects"})
    void priorEditionDoesNotAssignTheNewUsesToP128(String id) throws IOException {
        run(0,"--snapshot","20261225-r12","--paper","P128","--id",id);
        assertEquals(0,totals().get("observations"));
    }

    @ParameterizedTest
    @CsvSource({"default,vgam,1","20261225-r12,vgam,1","20261225-r13,vgam,1","20261225-r14,vgam,1","20261225-r15,vgam,1","20261225-r16,vgam,1","20261225-r11,vgam,0",
            "default,betareg,1","20261225-r12,betareg,1","20261225-r13,betareg,1","20261225-r14,betareg,1","20261225-r15,betareg,1","20261225-r16,betareg,1","20261225-r11,betareg,0"})
    void regressionLabelsStartWithRevisionTwelve(String edition, String id, int count) throws IOException {
        if (edition.equals("default")) run(0,"--id",id);
        else run(0,"--snapshot",edition,"--id",id);
        boolean vgam = id.equals("vgam");
        assertEquals(Map.of("papers",count,"labels",count,"paper_tool_pairs",count,"observations",count,
                "supplementary_citations",vgam ? count : 0,"different_versions",0,"skip_labels",0),totals());
        if (count == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        String label = vgam ? "VGAM" : "betareg";
        assertTrue(tool.startsWith(id+"\t"+label+"\tnative-subset-validated\t1\t1\tpublished\t"),tool);
        for (String phrase : List.of("StudyRegressionCli.java","study-regression "+id,
                "docs/literature/study-regression.md",vgam ? "AT probabilities" : "patient reference"))
            assertTrue(tool.contains(phrase),tool);
    }

    @ParameterizedTest
    @CsvSource({"P128,VGAM,4401,56,AD PRS,predicted probabilities","P137,betareg,4402,84,FFPE-PS,patient coefficients"})
    void studyRegressionMatchesModelsAndKeepsPackageVersionsSeparate(String paper, String label, int number,
            int paragraph, String query, String detail) throws IOException {
        run(0,"--paper",paper,"--tool",label,"--search",query);
        assertEquals(1,totals().get("observations"));
        var row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        boolean vgam = paper.equals("P128");
        assertTrue(row.startsWith(number+"\t"+paper+"\t"+(vgam ? "vgam" : "betareg")+"\t"+label+"\t"
                +(vgam ? "1.1-6" : "")+"\t"),row);
        assertTrue(row.contains(detail) && row.contains("\tarticle\tMethods / "),row);
        assertTrue(row.contains("/ body paragraph "+paragraph+"\thttps://pmc-oa-opendata."),row);
        if (vgam) {
            assertTrue(row.contains("\t1.1-6\tpdf-visual\t"),row);
            assertTrue(row.contains("/41588_2026_2722_MOESM2_ESM.pdf#page=1\tsame\t"),row);
        } else assertTrue(row.contains("\tno-supplement\t"),row);
    }

    @ParameterizedTest
    @CsvSource({"vgam,1.1-6,1","betareg,4.4.2,0"})
    void regressionReleaseFiltersUseThePackageVersion(String id, String version, int matches) throws IOException {
        run(0,"--id",id,"--release",version);
        assertEquals(matches,totals().get("observations"));
        assertEquals(matches,totals().get("supplementary_citations"));
    }

    @ParameterizedTest
    @CsvSource({"default,pwr,1,1","20261225-r11,pwr,1,1","20261225-r12,pwr,1,1","20261225-r13,pwr,1,1","20261225-r14,pwr,1,1","20261225-r15,pwr,1,1","20261225-r16,pwr,1,1","20261225-r10,pwr,0,0",
            "default,review-r-stats,41,63","20261225-r11,review-r-stats,41,63","20261225-r12,review-r-stats,41,63","20261225-r13,review-r-stats,41,63","20261225-r14,review-r-stats,41,63","20261225-r15,review-r-stats,41,63","20261225-r16,review-r-stats,41,63","20261225-r10,review-r-stats,39,61"})
    void proportionAndPowerRolesStartWithRevisionEleven(String edition, String id, int papers, int uses)
            throws IOException {
        if (edition.equals("default")) run(0,"--id",id);
        else run(0,"--snapshot",edition,"--id",id);
        var counts = totals();
        assertEquals(papers,counts.get("papers"));
        assertEquals(papers,counts.get("paper_tool_pairs"));
        assertEquals(uses,counts.get("observations"));
        if (uses == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.contains("docs/literature/proportion-power.md"),tool);
        if (id.equals("pwr")) {
            assertTrue(tool.startsWith("pwr\tpwr\tnative-subset-validated\t1\t1\tpublished\t"),tool);
            assertTrue(tool.contains("PwrCli.java") && tool.contains("Use pwr") && tool.contains("target power"),tool);
        } else {
            assertTrue(tool.startsWith("review-r-stats\tR stats\tupstream-adapter-validated\t"),tool);
            assertTrue(tool.contains("r-stats prop-test") && tool.contains("r-stats cor"),tool);
        }
    }

    @ParameterizedTest
    @CsvSource({"P011,review-r-stats,4398,70,TA repeats,4.3.2","P036,review-r-stats,4399,70,0.5,''",
            "P075,pwr,4400,83,mouse experiments,''"})
    void proportionAndPowerSearchPreservesOnlyReportedReleases(String paper, String id,
            int number, int paragraph, String phrase, String version) throws IOException {
        run(0,"--paper",paper,"--id",id,"--search",phrase);
        assertEquals(Map.of("papers",1,"labels",1,"paper_tool_pairs",1,"observations",1,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        var row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(number+"\t"+paper+"\t"+id+"\t"),row);
        assertEquals(version,row.split("\t",-1)[4]);
        assertTrue(row.contains("\tno-supplement\t"),row);
        assertTrue(row.contains("\tarticle\tMethods / "),row);
        assertTrue(row.contains("/ body paragraph "+paragraph+"\thttps://pmc-oa-opendata."),row);
        assertTrue(row.contains(phrase),row);
    }

    @ParameterizedTest
    @CsvSource({"default,4","20261225-r10,4","20261225-r11,4","20261225-r12,4","20261225-r13,4","20261225-r14,4","20261225-r15,4","20261225-r16,4","20261225-r9,0"})
    void parallelDistStartsWithRevisionTen(String edition, int count) throws IOException {
        if (edition.equals("default")) run(0,"--id","paralleldist");
        else run(0,"--snapshot",edition,"--tool","parallelDist");
        int n = count > 0 ? 1 : 0;
        assertEquals(Map.of("papers",2*n,"labels",n,"paper_tool_pairs",2*n,"observations",count,
                "supplementary_citations",3*n,"different_versions",0,"skip_labels",0),totals());
        if (count == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith("paralleldist\tparallelDist\tnative-subset-validated\t2\t4\tpublished\t"),tool);
        for (String phrase : List.of("ParallelDistCli.java","parallel-dist --input","--method bray",
                "--transform hellinger","--method jaccard","--method euclidean","docs/literature/parallel-dist.md"))
            assertTrue(tool.contains(phrase),tool);
    }

    @ParameterizedTest
    @CsvSource({"P054,decay,4394,69,Bray","P054,Jaccard,4395,77,18S",
            "P054,nitrifier,4396,92,Bray","P156,Euclidean,4397,52,40-bp"})
    void parallelDistRetainsArticleMethodsAndMatchingReleaseEvidence(String paper, String query,
            int number, int paragraph, String method) throws IOException {
        run(0,"--paper",paper,"--id","paralleldist","--search",query);
        assertEquals(1,totals().get("observations"));
        var row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        boolean versioned = paper.equals("P054");
        assertTrue(row.startsWith(number+"\t"+paper+"\tparalleldist\tparallelDist\t"
                + (versioned ? "0.2.6" : "")+"\t"),row);
        assertTrue(row.contains(method),row);
        assertTrue(row.contains("\tarticle\tMethods / "),row);
        assertTrue(row.contains("/ body paragraph "+paragraph+"\thttps://pmc-oa-opendata."),row);
        if (versioned) {
            assertTrue(row.contains("\t0.2.6\tpdf-visual\t"),row);
            assertTrue(row.contains("/41586_2025_9794_MOESM2_ESM.pdf#page=1\tsame\t"),row);
        } else assertTrue(row.contains("\tno-supplement\t"),row);
    }

    @ParameterizedTest
    @CsvSource({"--release,0.2.6,3","--edition,0.2.6,3","--release,0.2.4,0","--edition,0.2.4,0"})
    void parallelDistUsesTheReportedRuntimeAndDoesNotCountTheBibliography(String filter,
            String release, int count) throws IOException {
        run(0,"--tool","parallelDist",filter,release);
        assertEquals(count,totals().get("observations"));
        assertEquals(count,totals().get("supplementary_citations"));
        assertFalse(read("observations.tsv").contains("\tP156\t"));
    }

    @ParameterizedTest
    @CsvSource({"default,gamlss,gamlss,2", "20261225-r9,gamlss,gamlss,2", "20261225-r10,gamlss,gamlss,2","20261225-r11,gamlss,gamlss,2","20261225-r12,gamlss,gamlss,2","20261225-r13,gamlss,gamlss,2","20261225-r14,gamlss,gamlss,2","20261225-r15,gamlss,gamlss,2","20261225-r16,gamlss,gamlss,2", "20261225-r8,gamlss,gamlss,0",
                "default,gamlss-cens,gamlss.cens,1", "20261225-r9,gamlss-cens,gamlss.cens,1", "20261225-r10,gamlss-cens,gamlss.cens,1","20261225-r11,gamlss-cens,gamlss.cens,1","20261225-r12,gamlss-cens,gamlss.cens,1","20261225-r13,gamlss-cens,gamlss.cens,1","20261225-r14,gamlss-cens,gamlss.cens,1","20261225-r15,gamlss-cens,gamlss.cens,1","20261225-r16,gamlss-cens,gamlss.cens,1",
                "20261225-r8,gamlss-cens,gamlss.cens,0",
                "default,review-survival,survival,3", "20261225-r9,review-survival,survival,3", "20261225-r10,review-survival,survival,3","20261225-r11,review-survival,survival,3","20261225-r12,review-survival,survival,3","20261225-r13,review-survival,survival,3","20261225-r14,review-survival,survival,3","20261225-r15,review-survival,survival,3","20261225-r16,review-survival,survival,3",
                "20261225-r8,review-survival,survival,1"})
    void p155SeparatesCountCensoringAndSurvivalRoles(String edition, String key, String name, int count)
            throws IOException {
        if (edition.equals("default")) run(0,"--paper","P155","--id",key);
        else run(0,"--snapshot",edition,"--paper","P155","--tool",name);
        int n = count > 0 ? 1 : 0;
        assertEquals(Map.of("papers",n,"labels",n,"paper_tool_pairs",n,"observations",count,
                "supplementary_citations",0,"different_versions",0,"skip_labels",0),totals());
        if (count == 0) {
            assertTrue(read("WARNINGS.md").contains("No matches"));
            return;
        }
        var tool = read("tools.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(tool.startsWith(key+"\t"+name+"\tnative-subset-validated\t1\t"+count+"\tpublished\t"),tool);
        if (key.equals("review-survival")) {
            for (String part : List.of("RSurvivalCli.java","r-survival km","r-survival logrank --rho 0",
                    "docs/literature/r-survival/NATIVE.md")) assertTrue(tool.contains(part),tool);
            assertTrue(read("observations.tsv").contains("TCGA pancreatic cancer comparison"));
        } else {
            for (String part : List.of("GamlssCli.java","gamlss logno-rc","docs/literature/gamlss.md"))
                assertTrue(tool.contains(part),tool);
            if (key.equals("gamlss")) {
                assertTrue(tool.contains("gamlss nbi"),tool);
                assertTrue(tool.contains("gamlss poisson"),tool);
            }
        }
    }

    @ParameterizedTest
    @CsvSource({"gamlss,NBI,4389,'Fig4b.r#L24,L33',Poisson",
                "gamlss,LOGNOrc,4390,Fig4c.r#L34-L35,location and scale",
                "gamlss-cens,gen.cens,4391,'Fig4c.r#L20-L21,L34-L35',LOGNOrc",
                "review-survival,Kaplan-Meier,4392,Fig4c.r#L61-L71,survfit",
                "review-survival,Mann-Whitney-Wilcoxon,4393,'Fig2e.r#L19,L70',survdiff"})
    void p155SearchPreservesReleasedCallsAndCaptionDifferences(String key, String term, int id,
            String location, String role) throws IOException {
        run(0,"--paper","P155","--id",key,"--search",term);
        assertEquals(1,totals().get("observations"));
        var row = read("observations.tsv").lines().skip(1).findFirst().orElseThrow();
        assertTrue(row.startsWith(id+"\tP155\t"+key+"\t"),row);
        assertEquals("",row.split("\t",-1)[4]);
        assertTrue(row.contains("\tno-supplement\t"),row);
        assertTrue(row.contains(role),row);
        assertTrue(row.contains("\treleased analysis code\t"+location+"\t"),row);
        assertTrue(row.contains("/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/"),row);
    }

    @ParameterizedTest
    @CsvSource({"R021,scanpy,4358,CellHint,--cell-cycle true,3",
            "R043,leiden,4359,0.03,--engine java,1",
            "R045,leiden,4360,Harmony,--engine java,1",
            "P250,tsne,4361,MILTON,--method tsne,1",
            "P250,louvain,4362,ICD-10,--method louvain,1"})
    void revisionAddsReportedRolesWithoutGuessingVersions(String paper, String tool, int row,
                                                          String detail, String advice, int count) throws IOException {
        run(0,"--paper",paper,"--id",tool);
        assertEquals(count,totals().get("observations"));
        assertEquals(1,totals().get("paper_tool_pairs"));
        var observation = read("observations.tsv").lines().filter(l -> l.startsWith(row+"\t")).findFirst().orElseThrow();
        assertEquals("",observation.split("\t",-1)[4]);
        assertTrue(observation.contains(detail),observation);
        assertTrue(observation.contains("body paragraph"),observation);
        assertTrue(read("tools.tsv").contains(advice));
    }

    @ParameterizedTest
    @CsvSource({"R021,scanpy,2","R043,leiden,0","R045,leiden,0","P250,tsne,0","P250,louvain,0"})
    void originalDecember24RemainsSelectable(String paper, String tool, int count) throws IOException {
        run(0,"--snapshot","20261224","--paper",paper,"--id",tool);
        assertEquals(count,totals().get("observations"));
    }
}
