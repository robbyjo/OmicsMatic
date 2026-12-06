/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NfcoreLegacyOciTest {
    private static final String PREFIX = "/opt/pipelines/qualified-1.2.1";

    private static Map<String, Object> request(boolean chip, boolean oci) {
        var fields = new LinkedHashMap<String, Object>();
        fields.put("schema_version", oci ? 2 : 1);
        fields.put("pipeline_profile", chip ? NfcoreChipseqRequest.PROFILE : NfcoreAtacseq121Request.PROFILE);
        fields.put("engine_recipe", "/inputs/engine-recipe.json");
        fields.put("executor_cpus", 4);
        fields.put("executor_memory_bytes", 4294967296L);
        if (oci) {
            fields.put("execution_backend", NfcoreLegacyOci.BACKEND);
            fields.put("oci_home", PREFIX);
        } else {
            fields.put("container_home", "/opt/apptainer");
            fields.put(chip ? "image" : "images", chip ? "/inputs/chipseq.sif" : "/inputs/images.json");
        }
        if (chip) {
            fields.put("read_mode", "single");
            fields.put("peak_type", "broadPeak");
            fields.put("minimum_replicates", 1);
        }
        return fields;
    }

    @Test void distinguishBothFamiliesAndOriginalSchemas() throws IOException {
        for (boolean oci : List.of(false, true)) {
            assertEquals(oci, NfcoreChipseqRequest.userspaceRequest(request(true, oci)));
            assertEquals(oci, NfcoreAtacseq121Request.userspaceRequest(request(false, oci)));
        }
    }

    @Test void preventMixedOrIncompleteRuntimeSelections() {
        var chip = request(true, true);
        chip.put("image", "/inputs/chipseq.sif");
        assertThrows(IOException.class, () -> NfcoreChipseqRequest.userspaceRequest(chip));
        var atac = request(false, false);
        atac.put("oci_home", PREFIX);
        assertThrows(IOException.class, () -> NfcoreAtacseq121Request.userspaceRequest(atac));
        var missing = request(false, true);
        missing.remove("oci_home");
        assertThrows(IOException.class, () -> NfcoreAtacseq121Request.userspaceRequest(missing));
        var wrong = request(true, true);
        wrong.put("execution_backend", "unrecognized");
        assertThrows(NextflowProcess.Unavailable.class, () -> NfcoreChipseqRequest.userspaceRequest(wrong));
    }

    @Test void reproduceOriginalThreeShellTokensAndExecutorCapacity() throws IOException {
        assertEquals("process.executor = 'local'\nexecutor.cpus = 4\nexecutor.memory = '4294967296 B'\n"
                + "process.shell = ['/opt/pipelines/qualified-1.2.1/bin/exec', '/bin/bash', '-euo', 'pipefail']\n",
                NfcoreLegacyOci.overlay(PREFIX, 4, 4294967296L));
        assertThrows(IOException.class, () -> NfcoreLegacyOci.overlay(PREFIX, 0, 4294967296L));
        assertThrows(IOException.class, () -> NfcoreLegacyOci.overlay(PREFIX, 4, 1));
    }

    @Test void portableInventoryRequiresExactImageAndBothSuccessfulFullVerifications(@TempDir Path root) throws Exception {
        for (String pipeline : List.of("chipseq", "atacseq")) {
            Path work = Files.createDirectory(root.resolve(pipeline));
            Path declaration = work.resolve("RUNTIME.json");
            try (var stream = getClass().getResourceAsStream(NfcoreLegacyOci.RESOURCES + pipeline + "-runtime.json")) {
                assertNotNull(stream);
                Files.copy(stream, declaration);
            }
            var manifest = NextflowFiles.object(NextflowFiles.json(declaration, 1048576));
            var inventory = NextflowFiles.object(manifest.get("inventory"));
            for (String name : List.of("inventory-before", "guest-health", "inventory-after")) {
                Path stage = Files.createDirectory(work.resolve(name));
                var command = name.equals("guest-health") ? List.of(PREFIX + "/bin/exec", "/bin/true") : List.of(PREFIX + "/bin/verify");
                NextflowFiles.writeJson(stage.resolve("process.json"), Map.of("status", "completed-process-only", "command", command,
                        "exit_code", 0, "owned_live_after_cleanup", List.of()));
                if (!name.equals("guest-health")) NextflowFiles.writeJson(stage.resolve("process.stdout"), Map.of("status", "PASS",
                        "pipeline", "nf-core/" + pipeline, "entries", inventory.get("entries"), "inventory_sha256", inventory.get("sha256")));
            }
            assertEquals(NextflowFiles.pin(declaration, 1048576, () -> { }), NfcoreLegacyOci.verifySaved(work, pipeline, PREFIX));
            assertThrows(IOException.class, () -> NfcoreLegacyOci.verifySaved(work, pipeline, "/different"));
            assertThrows(IOException.class, () -> NfcoreLegacyOci.verifySaved(work, pipeline.equals("chipseq") ? "atacseq" : "chipseq", PREFIX));
            Files.writeString(work.resolve("inventory-after/process.stdout"), "{}");
            assertThrows(IOException.class, () -> NfcoreLegacyOci.verifySaved(work, pipeline, PREFIX));
        }
    }

    @Test void rejectAmbiguousOrUnrepresentableRuntimeLocations() {
        for (String home : List.of("./runtime", "/opt/../runtime", "/opt/./runtime", "/opt//runtime", "/opt/runtime/",
                "/opt/a\nb", "/opt/'quoted'", "/opt/a,b", "/opt/with space", "/opt/${value}")) {
            var request = request(false, true);
            request.put("oci_home", home);
            assertThrows(IOException.class, () -> NfcoreAtacseq121Request.userspaceRequest(request), home);
            assertThrows(IOException.class, () -> NfcoreLegacyOci.overlay(home, 2, 33554432), home);
        }
    }
}
