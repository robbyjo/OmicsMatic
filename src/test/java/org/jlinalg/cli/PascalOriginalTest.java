/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PascalOriginalTest {
    @TempDir Path temp;

    private int run(String... args) {
        var text = new PrintStream(new ByteArrayOutputStream());
        return PascalOriginal.run(args, text, text);
    }

    private List<String> inputs(String op) throws Exception {
        Path gwas = Files.writeString(temp.resolve("gwas"), "rs1\t0.01\n");
        Path genes = Files.writeString(temp.resolve("genes"), "uc1\tchr1\t+\t1\t2\tA\t.\t1\n");
        var args = new ArrayList<>(List.of(op, "--gwas", gwas.toString(), "--genes", genes.toString(),
                "--reference-prefix", temp.resolve("EUR").toString(), "--out", temp.resolve("out").toString()));
        if (op.startsWith("pathway")) {
            args.add("--sets");
            args.add(Files.writeString(temp.resolve("sets.gmt"), "group\t.\t1\n").toString());
        }
        return args;
    }

    @Test void normalHelpNamesDataAndRuntime() {
        var buffer = new ByteArrayOutputStream();
        assertEquals(0, PascalCli.run(new String[]{"pathway-original", "--help"}, new PrintStream(buffer), System.err));
        assertTrue(buffer.toString().contains("--reference-prefix"));
        assertTrue(buffer.toString().contains("--runtime-dir"));
    }

    @Test void missingRuntimeProducesAnActionableSkipWithoutScores() throws Exception {
        var args = inputs("pathway-original");
        args.addAll(List.of("--runtime-dir", temp.resolve("missing-install").toString()));
        assertEquals(3, run(args.toArray(String[]::new)));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("pascal_original_install.py"));
        assertFalse(Files.exists(temp.resolve("out/pathway-scores.tsv")));
    }

    @Test void missingPublicInputProducesSkip() throws Exception {
        var args = inputs("gene-original");
        Files.delete(temp.resolve("gwas"));
        assertEquals(3, run(args.toArray(String[]::new)));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("--gwas"));
    }

    @Test void chromosomeAndOriginalAnnotationModesAreChecked() throws Exception {
        var args = inputs("pathway-original");
        args.addAll(List.of("--annotation-format", "bed"));
        assertEquals(2, run(args.toArray(String[]::new)));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("UCSC"));
    }

    @Test void cannotReuseOutputDirectoryOrSupplyPathwayParametersOnGeneOnlyRoute() throws Exception {
        var args = inputs("gene-original");
        args.addAll(List.of("--fusion-mb", "2"));
        assertEquals(2, run(args.toArray(String[]::new)));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("pathway-original"));
        assertEquals(2, run(args.toArray(String[]::new)));
    }

    @Test void readsLiteralStockHeadersAndAcceptsFarebrotherFallback() throws Exception {
        Path raw = Files.createDirectory(temp.resolve("raw"));
        Files.writeString(raw.resolve("gwas.sum.genescores.txt"),
                "chromosome\tstart\tend\tstrand\tgene_id\tgene_symbol\tnumSnps\tpvalue\tStatus\n"
                + "chr1\t2\t3\t+\tGENE1\tGENE1\t3\t0.02\tDAVIES_FAIL_FAREBROTHER_SUCCESS\n");
        Files.writeString(raw.resolve("gwas.PathwaySet--sets--sum.txt"),
                "Name\tchi2Pvalue\tGenes\tGeneScores\nset\t0.04\tGENE1\t0.02\n");
        var warnings = new ArrayList<String>();
        PascalOriginal.collect(raw, temp, true, warnings);
        assertTrue(warnings.isEmpty());
        assertTrue(Files.isRegularFile(temp.resolve("gene-scores.tsv")));
        assertTrue(Files.isRegularFile(temp.resolve("pathway-scores.tsv")));
    }

    @Test void preservesTheOriginalEmptyResultAndExplicitWarning() throws Exception {
        Path raw = Files.createDirectory(temp.resolve("raw"));
        Files.createFile(raw.resolve("gwas.sum.genescores.txt"));
        var warnings = new ArrayList<String>();
        PascalOriginal.collect(raw, temp, false, warnings);
        assertEquals(0, Files.size(temp.resolve("gene-scores.tsv")));
        assertTrue(warnings.get(0).contains("no scored rows"));
    }
}
