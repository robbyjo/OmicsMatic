/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.ZipFile;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GsaMixerNativeTest {
    @TempDir Path temp;

    private String input(String file, String contents) throws IOException {
        return Files.writeString(temp.resolve(file),contents).toString();
    }

    private int run(String output, String... command) {
        var args = new ArrayList<>(List.of(command));
        args.add("--out"); args.add(temp.resolve(output).toString());
        try (var stream = new PrintStream(OutputStream.nullOutputStream())) {
            return GsaMixerCli.run(args.toArray(String[]::new),stream,stream);
        }
    }

    @Test void partitionsInclusiveOverlappingWindowsAndSumsDrawsBeforeComputingSd() throws Exception {
        String bim = input("ref.bim","1 a 0 10 A C\n1 d 0 40 G T\n1 b 0 20 A T\n1 c 0 30 C G\n1 e 0 50 C T\n");
        String header = "chrnumvec\th2vec\tmafvec\n";
        String full = input("full.tsv",header+"1\t1\t0.5\n1\t4\t0.5\n1\t2\t0.5\n1\t3\t0.5\n1\t5\t0.5\n");
        String baseline = input("base.tsv",header+"1\t1\t0.5\n".repeat(5));
        String sets = input("sets.tsv","GO\tGENE\tCHR\tFROM\tTO\ncoding_genes\tALL\t1\t10\t40\nGOBP_T\tA\t1\t10\t30\nGOBP_T\tB\t1\t20\t30\n");
        String draws = input("draws.tsv","SNP\tsample_1\tsample_2\na\t1\t2\nd\t4\t8\nb\t2\t4\nc\t3\t6\ne\t5\t10\n");
        assertEquals(0,run("p","partition","--full-snps",full,"--baseline-snps",baseline,"--bim",bim,"--sets",sets,
                "--draws",draws,"--extend-bp","0","--exclude-ranges","1:20-20"));
        var rows = Files.readAllLines(temp.resolve("p/partition.tsv"));
        String[] group = rows.get(3).split("\t");
        assertEquals("GOBP_T",group[0]); assertEquals("2",group[1]); assertEquals(4,Double.parseDouble(group[2]));
        assertEquals(2,Double.parseDouble(group[3])); assertEquals(3,Double.parseDouble(group[4]));
        assertEquals(2.0/3,Double.parseDouble(group[8]),1e-14); assertEquals(1.5,Double.parseDouble(group[10]));
        assertEquals(5,Double.parseDouble(rows.get(1).split("\t")[2]));
        assertEquals(0,run("se","partition","--full-snps",full,"--baseline-snps",baseline,"--bim",bim,"--sets",sets,"--extend-bp","0"));
        assertTrue(Files.readString(temp.resolve("se/WARNINGS.md")).contains("Posterior"));
        Files.writeString(Path.of(draws),"SNP\th\nWRONG\t1\n");
        assertEquals(2,run("bad","partition","--full-snps",full,"--baseline-snps",baseline,"--bim",bim,"--sets",sets,"--draws",draws));
        assertFalse(Files.exists(temp.resolve("bad/partition.tsv")));
    }

    @Test void paperFiltersKeepStrictBoundariesAndDistinctCorrectionFamilies() throws Exception {
        String tab = input("table.tsv","trait\tcollection\tset\tenrich\tmixer_aic\tmagma_p\ttested_sets\n"
            +"CVD\tGO\tone\t1.5\t0\t0.0004\t100\nCVD\tGO\ttwo\t1\t1\t0.0005\t100\nCVD\tGO\tthree\t1.2\t1\t\t100\n"
            +"CVD\tATC\tone\t0.7\t1\t0.004\t10\nCVD\tATC\tfour\t1.7\t\t0.003\t10\n");
        assertEquals(0,run("s","select","--enrichment",tab));
        assertEquals(2,Files.readAllLines(temp.resolve("s/exploratory.tsv")).size());
        assertEquals(4,Files.readAllLines(temp.resolve("s/magma-prefilter.tsv")).size());
        assertEquals(3,Files.readAllLines(temp.resolve("s/magma-enriched.tsv")).size());
        assertEquals(1,Files.readAllLines(temp.resolve("s/intersection.tsv")).size());
        assertTrue(Files.readString(temp.resolve("s/WARNINGS.md")).contains("unassessed"));
    }

    @Test void reportReproducesSourcePruningLooAndWorkbookColumns() throws Exception {
        String head = "GO\tNGENES\th2\th2_std\th2_base\tenrich\tenrich_std\tloglike_diff\tloglike_df\tloglike_aic\n";
        String tail = "\t1\t.1\t1\t";
        String enrich = input("results.tsv",head+"coding_genes\t20\t10\t1\t5\t1\t.1\t10\t3\t14\n"
            +"GOBP_A\t5"+tail+"2\t.2\t3\t1\t4\nGOBP_A_excl_X\t4"+tail+"1.5\t.3\t1\t1\t0\n"
            +"GOBP_A_excl_Y\t4"+tail+".7\t.5\t2\t1\t2\nX\t1"+tail+"3\t.2\t2\t1\t2\n");
        String gs = input("mset","FULL_NAME P\nGOBP_A 0.01\nGOBP_B 0.3\n");
        String ge = input("mgene","GENE P\nX 0.08\n");
        String pruned = input("pruned","GO\nGOBP_A\n");
        for (String mode : List.of("original","listed"))
            assertEquals(0,run(mode,"report","--enrichment",enrich,"--magma-sets",gs,"--magma-genes",ge,"--pruned",pruned,"--prune-mode",mode));
        var defaultRows = Files.readAllLines(temp.resolve("original/ST5.tsv"));
        assertEquals(2,defaultRows.size()); assertTrue(defaultRows.get(1).endsWith("\tY\t0.70\t0.50\tX Y"));
        assertTrue(defaultRows.get(1).contains("\t1.00e-02\t1\t0.100000\t0.010000\t0.200000"));
        assertEquals(1,Files.readAllLines(temp.resolve("listed/ST7.tsv")).size());
        assertEquals(2,Files.readAllLines(temp.resolve("listed/ST9.tsv")).size());
        try (var workbook = new ZipFile(temp.resolve("original/SupplementaryTables.xlsx").toFile())) {
            assertNotNull(workbook.getEntry("xl/worksheets/sheet3.xml"));
        }
    }

    @Test void posteriorUncertaintyUsesTheSourcePrecisionWithinEachChromosome() throws Exception {
        // The original sparse float32 dot rounds each total back to one before computing SD.
        String bim = input("float.bim","1 a 0 21 A G\n1 b 0 22 C T\n");
        String point = input("float.tsv","chrnumvec\th2vec\tmafvec\n1\t1.0\t0.25\n1\t0.00000003\t0.25\n");
        String sets = input("floatsets.tsv","GO\tGENE\tCHR\tFROM\tTO\ncoding_genes\tQ\t1\t21\t22\n");
        String samples = input("floatdraws.tsv","SNP\td1\td2\na\t1\t1\nb\t0.00000003\t0.00000001\n");
        assertEquals(0,run("float","partition","--full-snps",point,"--baseline-snps",point,"--bim",bim,
                "--sets",sets,"--draws",samples,"--extend-bp","0"));
        String[] row = Files.readAllLines(temp.resolve("float/partition.tsv")).get(2).split("\t");
        assertEquals(1,Double.parseDouble(row[2]));
        assertEquals(0,Double.parseDouble(row[3]));
    }

    @Test void missingInputSkipsWithoutPublishingResults() throws IOException {
        assertEquals(3,run("missing","select","--enrichment",temp.resolve("absent.tsv").toString()));
        assertTrue(Files.readString(temp.resolve("missing/WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(temp.resolve("missing/decisions.tsv")));
    }
}
