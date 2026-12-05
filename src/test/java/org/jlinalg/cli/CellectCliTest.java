/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CellectCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream terminal = new ByteArrayOutputStream();

    int run(String operation, String output, String... args) {
        List<String> command = new ArrayList<>(List.of(operation, "--out", dir.resolve(output).toString()));
        command.addAll(List.of(args));
        try (var log = new PrintStream(terminal)) { return CellectCli.run(command.toArray(String[]::new), log, log); }
    }

    String file(String name, String text) throws IOException {
        Path path = dir.resolve(name);
        Files.writeString(path, text);
        return path.toString();
    }

    @Test void exposesWorkflowAndRecoveryOptions() {
        try (var log = new PrintStream(terminal)) { assertEquals(0, CellectCli.run(new String[]{"--help"}, log, log)); }
        for (String op : List.of("map-genes", "annotate", "ld-scores", "prioritize"))
            assertTrue(terminal.toString().contains("cellect " + op + " "));
        assertTrue(terminal.toString().contains("CELLECT_RUNTIME"));
    }

    @Test void mapsCellexTableAndRetainsBothSidesOfAliasCollisions() throws IOException {
        Path es = dir.resolve("esmu.tsv.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(es))) {
            gz.write(("gene_id\tAdipo\tB\nID1\t0.20\t1\nAlias\t0.15\t1\nKeep\t0.90\t0\n"
                    + "Ambig\t0.2\t0\nMissing\t0\t1\nOutside\t1\t1\n").getBytes(StandardCharsets.UTF_8));
        }
        String coords = file("coords","ID1 1 1 9 + Alias\nID2 1 10 25 + Keep\nID3 1 26 27 + Ambig\n");
        String names = file("names","ensembl_gene_id\tgene_name_optimal\tgene_name_version\n"
                + "ID2\tKeep\tKeep.1\nOLD\tAmbig\tOutside\n");
        assertEquals(0, run("map-genes","mapping","--specificity",es.toString(),"--gene-coordinates",coords,"--gene-map",names));
        Path output = dir.resolve("mapping/results");
        assertEquals("gene,Adipo,B\nID2,0.90,0\n", Files.readString(output.resolve("specificity.csv")));
        String log = Files.readString(output.resolve("crosswalk.tsv"));
        assertEquals(2, log.split("multiple_source_labels_for_one_id", -1).length - 1);
        assertTrue(log.contains("ambiguous_exact_labels"));
        assertTrue(log.contains("v90_exact_outside_v91_coordinate_set"));
        assertTrue(Files.readString(dir.resolve("mapping/WARNINGS.md")).contains("5 of 6"));
        String bim = file("chr1.bim","1 rs1 0 15 A C\n1 rs2 0 80 A T\n");
        assertEquals(0, run("annotate","anno","--specificity",output.resolve("specificity.csv").toString(),
                "--gene-coordinates",coords,"--chrom-sizes",file("sizes","1 100\n"),"--bim",bim,"--chrom","1","--window-kb","0"));
        try (var table = FollowupSupport.textReader(dir.resolve("anno/results/annotation.tsv.gz"))) {
            assertEquals("Adipo\tB", table.readLine());
            assertArrayEquals(new double[]{0.9,0}, Arrays.stream(table.readLine().split("\t")).mapToDouble(Double::parseDouble).toArray());
            assertArrayEquals(new double[]{0,0}, Arrays.stream(table.readLine().split("\t")).mapToDouble(Double::parseDouble).toArray());
        }
    }

    @Test void acceptsSingleColumnFeatureFileAndReordersGeneColumnWithoutChangingScores() throws IOException {
        String matrix = file("input.csv","A,gene,B\n0.90,OnlyName,0.10\n");
        String coords = file("coords","ENSG1 22 1 10 + OnlyName\n");
        String map = file("symbols","ensembl_gene_id\tgene_name_optimal\tgene_name_version\nENSG1\tOnlyName\tOnlyName.1\n");
        assertEquals(0, run("map-genes","single","--specificity",matrix,"--gene-coordinates",coords,
                "--gene-map",map,"--features",file("genes.tsv","OnlyName\n")));
        assertEquals("gene,A,B\nENSG1,0.90,0.10\n",Files.readString(dir.resolve("single/results/specificity.csv")));
    }

    @Test void missingReferenceGetsProminentRestorationActionAndNoOverwrite() throws IOException {
        String es = file("s.csv","gene,A\nX,1\n");
        assertEquals(3,run("annotate","attempt","--specificity",es,"--chrom","1","--reference",dir.resolve("absent").toString()));
        Path warning = dir.resolve("attempt/WARNINGS.md");
        String first = Files.readString(warning);
        assertTrue(first.startsWith("SKIP3."));
        assertTrue(first.contains("Restore"));
        assertFalse(Files.exists(dir.resolve("attempt/results")));
        assertEquals(2,run("annotate","attempt","--specificity",es,"--chrom","1"));
        assertEquals(first,Files.readString(warning));
    }

    @Test void rejectsAmbiguousPrioritizationAndExplainsMissingRuntime() throws IOException {
        assertEquals(2,run("prioritize","mixed","--specificity","x","--ld-scores","y","--sumstats","z"));
        assertTrue(Files.readString(dir.resolve("mixed/WARNINGS.md")).contains("exactly one"));
        String es = file("s.csv","gene,A\nID,1\n"), gwas = file("sumstats","SNP\tN\tZ\nrs1\t1000\t1\n");
        assertEquals(3,run("prioritize","original","--specificity",es,"--sumstats",gwas,"--reference",dir.toString(),
                "--runtime",dir.resolve("missing-runtime").toString()));
        assertTrue(Files.readString(dir.resolve("original/WARNINGS.md")).contains("CELLECT_RUNTIME"));
    }

    @Test void keepsZeroMappingDecisionsAndMarksAnalysisUnreportable() throws IOException {
        assertEquals(2,run("map-genes","empty","--specificity",file("s.csv","gene,Type\nOther,0.5\n"),
                "--gene-coordinates",file("coords","ID1 1 1 10 + One\n"),
                "--gene-map",file("symbols","ensembl_gene_id\tgene_name_optimal\tgene_name_version\nID1\tOne\tOne.1\n")));
        assertTrue(Files.readString(dir.resolve("empty/results/crosswalk.tsv")).contains("no_exact_v90_or_v91_label"));
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).startsWith("FAIL2."));
    }

    @Test void preservesNonfiniteOriginalEstimatesAndRejectsDuplicateRows() throws IOException {
        Path r = Files.createDirectory(dir.resolve("fit"));
        Files.writeString(r.resolve("run.json"), RegenieRuntime.json(Map.of("version","1.3.0","operation","prioritize","status","completed","warnings",List.of())));
        Files.writeString(r.resolve("original.cell_type_results.txt"),"upstream results\n");
        String header = "annotation\tbeta\tbeta_se\tpvalue\n";
        Path table = r.resolve("prioritization.tsv");
        Files.writeString(table, header + "A\tNaN\t1\t0.1\n");
        List<String> warnings = new ArrayList<>();
        assertEquals("unreportable", CellectRuntime.checkResults("prioritize",r,warnings));
        Files.writeString(table, header + "A\t0.5\t0.2\t0.01\nB\tNA\tNA\tNA\n");
        assertEquals("completed-with-warnings", CellectRuntime.checkResults("prioritize",r,new ArrayList<>()));
        Files.writeString(table, header + "A\t0.5\t0.2\t0.01\nA\t1\t0.3\t0.1\n");
        assertThrows(IOException.class, () -> CellectRuntime.checkResults("prioritize",r,new ArrayList<>()));
    }
}
