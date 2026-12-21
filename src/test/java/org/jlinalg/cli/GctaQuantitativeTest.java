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
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GctaQuantitativeTest {
    private static final String LINEAR = "FASTGWA_LINEAR", MLM = "FASTGWA_MLM";
    private static final List<String> MODELS = List.of(LINEAR, MLM);
    @TempDir Path dir;
    private Path inputs;

    @BeforeEach void prepare() throws IOException {
        inputs = Files.createDirectory(dir.resolve("prepared cohort"));
        var fam = new StringBuilder();
        var pheno = new StringBuilder();
        var covar = new StringBuilder();
        var qcovar = new StringBuilder();
        var ids = new StringBuilder();
        var sparse = new StringBuilder();
        for (int i = 0; i < 8; i++) {
            String id = "F" + i + "\tI" + i;
            fam.append(id).append("\t0\t0\t1\t-9\n");
            ids.append(id).append('\n');
            pheno.append(id).append('\t').append(i * 3 % 7 - 2.25).append('\n');
            covar.append(id).append('\t').append(i % 2).append('\n');
            qcovar.append(id).append('\t').append(i + 20).append('\n');
            if (i == 1) sparse.append("1\t0\t0.125\n");
            sparse.append(i).append('\t').append(i).append("\t1\n");
        }
        Files.writeString(inputs.resolve("sample.fam"), fam);
        Files.writeString(inputs.resolve("sample.bim"), "1\trs1\t0\t101\tA\tC\n2\trs2\t0\t202\tG\tT\n");
        Files.write(inputs.resolve("sample.bed"), new byte[]{
                0x6c, 0x1b, 1, (byte)0xe0, (byte)0x8e, (byte)0xaf, (byte)0xe0});
        Files.writeString(inputs.resolve("trait"), pheno);
        Files.writeString(inputs.resolve("group"), covar);
        Files.writeString(inputs.resolve("age"), qcovar);
        Files.writeString(inputs.resolve("related.grm.id"), ids);
        Files.writeString(inputs.resolve("related.grm.sp"), sparse);
    }

    private Map<String,String> sparse() {
        return Map.of("ids", inputs.resolve("related.grm.id").toString(),
                "values", inputs.resolve("related.grm.sp").toString());
    }

    private Map<String,Object> request(String model) {
        var r = new LinkedHashMap<String,Object>();
        r.put("schema_version", 1);
        r.put("mode", "RUN");
        r.put("profile", "GCTA-1.94.1");
        r.put("engine", "original");
        r.put("model", model);
        r.put("out", dir.resolve(model).toString());
        r.put("runtime", dir.resolve("absent-gcta.exe").toString());
        r.put("preparation_note", "Synthetic autosomal quantitative study with eight complete samples");
        r.put("genotypes", Map.of("bed", inputs.resolve("sample.bed").toString(),
                "bim", inputs.resolve("sample.bim").toString(), "fam", inputs.resolve("sample.fam").toString()));
        r.put("phenotype", inputs.resolve("trait").toString());
        r.put("covar", inputs.resolve("group").toString());
        r.put("qcovar", inputs.resolve("age").toString());
        r.put("maf", .01);
        if (model.equals(MLM)) r.put("sparse", sparse());
        return r;
    }

    private static String argument(List<String> command, String flag) {
        assertEquals(1, Collections.frequency(command, flag), command.toString());
        return command.get(command.indexOf(flag) + 1);
    }

    @Test void commandsUseTheRequestedSingleStepAndCapturedInputs() throws IOException {
        for (String model : MODELS) {
            var effective = GctaWorkflowContracts.validate(request(model));
            var cmd = GctaWorkflowRuntime.command(effective, false);
            assertEquals(List.of(model.equals(MLM) ? "--fastGWA-mlm" : "--fastGWA-lr"),
                    cmd.stream().filter(flag -> flag.startsWith("--fastGWA")).toList());
            assertTrue(Collections.disjoint(cmd, List.of("--model-only", "--load-model", "--num-vec")));
            assertEquals("../inputs/genotypes", argument(cmd, "--bfile"));
            assertEquals("../inputs/phenotype", argument(cmd, "--pheno"));
            assertEquals("../inputs/covar", argument(cmd, "--covar"));
            assertEquals("../inputs/qcovar", argument(cmd, "--qcovar"));
            assertEquals(.01, Double.parseDouble(argument(cmd, "--maf")));
            assertEquals("result", argument(cmd, "--out"));
            assertEquals("1", argument(cmd, "--thread-num"));
            if (model.equals(MLM)) {
                assertEquals("../inputs/sparse", argument(cmd, "--grm-sparse"));
                assertEquals("2026", argument(cmd, "--seed"));
            } else {
                assertFalse(effective.containsKey("seed"));
                assertTrue(Collections.disjoint(cmd, List.of("--seed", "--grm-sparse")));
            }
        }
    }

    @Test void optionalCovariatesAreOmittedAndMafBoundsArePassedExactly() throws IOException {
        for (String model : MODELS) for (double maf : new double[]{.0001, .49}) {
            var r = request(model);
            r.remove("covar");
            r.remove("qcovar");
            r.put("maf", maf);
            var cmd = GctaWorkflowRuntime.command(GctaWorkflowContracts.validate(r), false);
            assertTrue(Collections.disjoint(cmd, List.of("--covar", "--qcovar")));
            assertEquals(maf, Double.parseDouble(argument(cmd, "--maf")));
        }
    }

    @Test void requiredFieldsAndExplicitNumericMafCannotBeInferred() {
        for (String model : MODELS) {
            for (String field : List.of("genotypes", "phenotype", "maf", "runtime")) {
                var r = request(model);
                r.remove(field);
                assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(r), field);
            }
            for (Object maf : List.of(.0, Math.nextDown(.0001), Math.nextUp(.49), Double.NaN,
                    Double.POSITIVE_INFINITY, "0.01", false)) {
                var r = request(model);
                r.put("maf", maf);
                assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(r));
            }
        }
    }

    @Test void binaryOnlySettingsAndNativeSubstitutionAreRejected() {
        for (String model : MODELS) {
            for (String field : List.of("binary_coding", "random_vectors")) {
                var r = request(model);
                r.put(field, field.equals("binary_coding") ? "0/1" : 10);
                assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(r), field);
            }
            var nativeRequest = request(model);
            nativeRequest.remove("runtime");
            nativeRequest.put("engine", "native");
            assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(nativeRequest));
        }
    }

    @Test void sparseAndSeedBelongOnlyToTheMixedModel() throws IOException {
        var linear = request(LINEAR);
        linear.put("sparse", sparse());
        assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(linear));
        linear.remove("sparse");
        linear.put("seed", 17);
        assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(linear));
        var mixed = request(MLM);
        mixed.remove("sparse");
        assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(mixed));
        mixed.put("sparse", Map.of("ids", sparse().get("ids")));
        assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(mixed));
        mixed.put("sparse", sparse());
        for (int seed : new int[]{1, Integer.MAX_VALUE}) {
            mixed.put("seed", seed);
            var cmd = GctaWorkflowRuntime.command(GctaWorkflowContracts.validate(mixed), false);
            assertEquals(Integer.toString(seed), argument(cmd, "--seed"));
        }
        for (Object seed : List.of(-1, 0, 1.5, 2147483648L, "17")) {
            mixed.put("seed", seed);
            assertThrows(IOException.class, () -> GctaWorkflowContracts.validate(mixed));
        }
    }

    /** The runtime is intentionally absent. Invalid prepared data must fail before that check. */
    private Path invoke(String model, int expected) throws IOException {
        Path requestFile = dir.resolve(model + ".json");
        Files.write(requestFile, RsemJson.bytes(request(model)));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, UTF_8)) {
            int code = GctaWorkflowCli.run(new String[]{"--request", requestFile.toString()}, stream, stream);
            assertEquals(expected, code, messages.toString(UTF_8));
        }
        Path out = dir.resolve(model);
        String tag = expected == 3 ? "SKIP3" : "FAIL2";
        assertTrue(messages.toString(UTF_8).contains(tag), messages.toString(UTF_8));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
        var status = SeuratDifferentialContracts.read(out.resolve("analysis-status.json"));
        assertEquals(false, status.get("results_admitted"));
        assertFalse(Files.exists(out.resolve("model-objects.json")));
        assertFalse(Files.exists(out.resolve("worker/result.fastGWA")));
        assertFalse(Files.exists(out.resolve("worker/null-model")));
        assertFalse(Files.exists(out.resolve("worker/association")));
        return out;
    }

    @Test void completeModelsSkipUnavailableRuntimeAndPreserveTheOriginalInputs() throws IOException {
        for (String model : MODELS) {
            Path out = invoke(model, 3);
            var r = request(model);
            for (var binding : GctaWorkflowContracts.bindings(r))
                assertArrayEquals(Files.readAllBytes(Path.of(binding.source())),
                        Files.readAllBytes(out.resolve(binding.name())), binding.name());
            assertEquals(model.equals(MLM), Files.exists(out.resolve("inputs/sparse.grm.sp")));
            assertEquals(model.equals(MLM), Files.exists(out.resolve("inputs/sparse.grm.id")));
            var captured = SeuratDifferentialContracts.read(out.resolve("effective-request.json"));
            assertEquals(model, captured.get("model"));
            assertEquals("original", captured.get("engine"));
            assertEquals(.01, ((Number)captured.get("maf")).doubleValue());
            var prepared = GctaWorkflowFiles.prepare(out, captured, true);
            assertEquals(8, prepared.samples().size());
            assertEquals(2, prepared.variants().size());
            assertEquals(3, prepared.fixedColumns());
        }
    }

    @Test void mixedModelRequiresEverySparseDiagonalEntry() throws IOException {
        Path sp = inputs.resolve("related.grm.sp");
        Files.writeString(sp, Files.readString(sp).replace("7\t7\t1\n", ""));
        invoke(MLM, 2);
        // A malformed matrix outside a linear request has no bearing on that model.
        invoke(LINEAR, 3);
    }

    @Test void mixedModelRequiresTheSameCompositeSampleIdentitiesAsTheBedCohort() throws IOException {
        Path ids = inputs.resolve("related.grm.id");
        Files.writeString(ids, Files.readString(ids).replace("F6\tI6", "Other\tI6"));
        invoke(MLM, 2);
    }

    @Test void constantQuantitativePhenotypeCannotReachTheRuntime() throws IOException {
        var trait = new StringBuilder();
        for (int i = 0; i < 8; i++)
            trait.append("F").append(i).append("\tI").append(i).append(i % 2 == 0 ? "\t2.5\n" : "\t2.50\n");
        Files.writeString(inputs.resolve("trait"), trait);
        for (String model : MODELS) invoke(model, 2);
    }

    @Test void incompleteCovariateCohortCannotBeSilentlyFiltered() throws IOException {
        Path age = inputs.resolve("age");
        Files.writeString(age, Files.readString(age).replace("F4\tI4\t24\n", ""));
        for (String model : MODELS) invoke(model, 2);
    }
}
