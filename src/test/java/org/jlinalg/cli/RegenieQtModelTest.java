/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieQtModelTest {
    @TempDir Path dir;
    private Path prefix, model, phenotype, index, prediction, metadata;

    @BeforeEach void prepare() throws IOException {
        prefix = dir.resolve("cohort");
        var fam = new StringBuilder();
        var traits = new StringBuilder("FID\tIID\tY\n");
        int[] y = {1, 3, 7, 9, 6, 4, 11, 14};
        for (int i = 0; i < y.length; i++) {
            fam.append("A s").append(i).append(" 0 0 1 -9\n");
            traits.append("A\ts").append(i).append('\t').append(y[i]).append('\n');
        }
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), "1 rs1 0 101 A C\n");
        // One variant, eight BIM A1 counts: 2, 2, 1, 0, 1, 0, 2, 1.
        Files.write(Path.of(prefix + ".bed"), new byte[]{0x6c, 0x1b, 1, (byte) 0xe0, (byte) 0x8e});
        model = Files.createDirectory(dir.resolve("step one"));
        phenotype = Files.writeString(model.resolve("phenotypes.tsv"), traits);
        index = Files.writeString(model.resolve("predictions.list"), "Y predictions/p0.loco\n");
        prediction = Files.writeString(Files.createDirectory(model.resolve("predictions")).resolve("p0.loco"),
                "FID_IID A_s7 A_s6 A_s5 A_s4 A_s3 A_s2 A_s1 A_s0\n1 .4 -.3 .2 -.1 -.4 .3 -.2 .1\n");
        metadata = model.resolve("regenie-model.json");
        seal();
    }

    // Mirror the portable step-1 model without requiring a REGENIE executable.
    private void seal() throws IOException {
        Path covariates = model.resolve("covariates.tsv");
        boolean adjusted = Files.isRegularFile(covariates);
        String covHash = adjusted ? ",\"covariates.tsv\":\"" + FollowupSupport.hash(covariates) + "\"" : "";
        Files.writeString(metadata, """
                {
                  "schema_version":1,"engine":"REGENIE","version":"%s",
                  "trait":"quantitative","binary_coding":"none","rint":false,"missing":"per-trait",
                  "phenotype_columns":["Y"],"covariate_columns":%s,"categorical":[],
                  "genome_build":"b37","fit_allele_order":"last",
                  "files_sha256":{
                    "phenotypes.tsv":"%s","predictions.list":"%s","predictions/p0.loco":"%s"%s
                  }
                }
                """.formatted(RegenieRuntime.VERSION, adjusted ? "[\"X\"]" : "[]",
                        FollowupSupport.hash(phenotype), FollowupSupport.hash(index),
                        FollowupSupport.hash(prediction), covHash));
    }

    private Path run(int expected, String name, String build, String... extra) {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", "qt-java", "--genotypes", prefix.toString(),
                "--model", model.toString(), "--genome-build", build, "--phenotype-columns", "Y",
                "--allele-order", "last", "--min-mac", "1", "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int result = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, result, bytes.toString(UTF_8));
        }
        Path results = out.resolve("results.tsv");
        assertEquals(expected == 0, Files.isRegularFile(results), bytes.toString(UTF_8));
        return results;
    }

    private static void checkFit(Path path, double beta, double se) throws IOException {
        try (var table = AnalysisFileSupport.open(path, "ID", "N", "BETA", "SE")) {
            var rows = table.getRecords();
            assertEquals(1, rows.size());
            var row = rows.get(0);
            assertEquals("rs1", row.get("ID"));
            assertEquals("8", row.get("N"));
            assertEquals(beta, Double.parseDouble(row.get("BETA")), 1e-9);
            assertEquals(se, Double.parseDouble(row.get("SE")), 1e-9);
        }
    }

    @Test void usesSealedPhenotypeAndPredictionWithoutChangingSource() throws IOException {
        String before = FollowupSupport.hash(metadata);
        checkFit(run(0, "plain", "b37"), -.8226077251954674, 2.009274615847722);
        assertEquals(before, FollowupSupport.hash(metadata));
        checkFit(run(0, "repeat", "b37"), -.8226077251954674, 2.009274615847722);
    }

    @Test void honorsTheSealedCovariateDesign() throws IOException {
        Files.writeString(model.resolve("covariates.tsv"), "FID\tIID\tX\n"
                + "A\ts4\t1\nA\ts0\t0\nA\ts3\t0\nA\ts6\t1\n"
                + "A\ts7\t1\nA\ts5\t1\nA\ts1\t0\nA\ts2\t0\n");
        seal();
        checkFit(run(0, "adjusted", "b37"), -.5008977998112092, 2.009574609517147);
    }

    @Test void rejectsAlteredPayloadEvenWhenPredictionsRemainNumeric() throws IOException {
        Files.writeString(prediction, Files.readString(prediction).replace(" .4 ", " .5 "));
        run(2, "modified-prediction", "b37");
    }

    @Test void rejectsWrongPhenotypeDigestWithIntactPayload() throws IOException {
        Files.writeString(metadata, Files.readString(metadata).replace(FollowupSupport.hash(phenotype), "0".repeat(64)));
        run(2, "wrong-digest", "b37");
    }

    @Test void rejectsResealedPredictionListPointingToAnotherFile() throws IOException {
        // Keep the index hash valid so failure requires checking the referenced prediction.
        Files.writeString(index, "Y predictions/p1.loco\n");
        seal();
        run(2, "wrong-file", "b37");
    }

    @Test void rejectsResealedPredictionListForAnotherTrait() throws IOException {
        Files.writeString(index, "OTHER predictions/p0.loco\n");
        seal();
        run(2, "wrong-trait", "b37");
    }

    @Test void requiresMatchingGenomeBuild() {
        run(2, "wrong-build", "b38");
    }

    @Test void rejectsConflictingExternalInputsAndTransformations() {
        run(2, "external-predictions", "b37", "--loco", prediction.toString());
        run(2, "rint-override", "b37", "--rint", "true");
        run(2, "external-phenotypes", "b37", "--phenotypes", phenotype.toString());
    }
}
