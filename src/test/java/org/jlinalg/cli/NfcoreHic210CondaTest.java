/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.junit.jupiter.api.Assertions.*;

class NfcoreHic210CondaTest {
    private static final String SYNTHETIC_HASH = "a".repeat(64);

    /** Metadata fixture for parser tests only. No Conda process or package is installed. */
    private record Fixture(Map<String,Object> declaration, List<Map<String,Object>> environments,
                           NfcoreHic210Request.Request request) { }

    private Fixture fixture() throws IOException {
        var source = NfcoreHic210Profile.objectResource("RECIPES.json", NfcoreHic210Profile.RECIPES);
        var request = NfcoreHic210Request.parse(NfcoreHic210RequestTest.condaRequest());
        var metadata = new LinkedHashMap<String,Object>();
        for (String field : List.of("schema_version","pipeline","revision","channels","processes"))
            metadata.put(field,source.get(field));
        metadata.put("conda_home",request.condaHome());
        metadata.put("activation",Map.of("conda_sha256",SYNTHETIC_HASH,"activate_sha256",SYNTHETIC_HASH));
        var environments = new ArrayList<Map<String,Object>>();
        for (Object item : list(source.get("environments"))) {
            var original = object(item);
            String id = text(original.get("id"));
            var recipe = strings(original.get("recipe"));
            var packages = new ArrayList<Map<String,Object>>();
            for (String specification : recipe) {
                String[] parts = specification.split("::|=",3);
                String name = parts[1], version = parts[2], build = "fixture_0";
                String url = "https://conda.anaconda.org/"+parts[0]+"/linux-64/"+name+"-"+version+"-"+build+".tar.bz2";
                packages.add(Map.of("name",name,"version",version,"build",build,"url",url,
                        "sha256",SYNTHETIC_HASH,"metadata_sha256",SYNTHETIC_HASH));
            }
            var declaration = new LinkedHashMap<String,Object>();
            declaration.put("id",id);
            declaration.put("prefix","/private/fixture-envs/"+id);
            declaration.put("recipe",recipe);
            declaration.put("packages",packages);
            environments.add(declaration);
        }
        metadata.put("environments",environments);
        return new Fixture(metadata,environments,request);
    }

    @Test void mapsEachSourceAliasToItsOwnRecipeIndependentOfEnvironmentOrder() throws Exception {
        var f = fixture();
        var parsed = NfcoreHic210Conda.parse(f.declaration(), f.request());
        String overlay = parsed.overlay(5,123456789L);
        assertEquals(19,f.environments().size());
        assertTrue(overlay.contains("executor.cpus = 5\nexecutor.memory = '123456789 B'"));
        var processes = list(f.declaration().get("processes"));
        assertEquals(processes.size(),overlay.lines().filter(line -> line.startsWith("  withName: ")).count());
        for (Object process : processes) {
            var row = object(process);
            String prefix = "/private/fixture-envs/"+row.get("recipe_id");
            assertTrue(overlay.contains("withName: '"+row.get("alias")+"' { conda = '"+prefix+"' }"));
            if ("COOLER_DUMP".equals(row.get("alias"))) assertEquals(prefix,parsed.coolerPrefix());
        }
        Collections.reverse(f.environments());
        assertEquals(overlay,NfcoreHic210Conda.parse(f.declaration(),f.request()).overlay(5,123456789L));
    }

    @Test void readsSerializedInstallerMetadataThroughThePublicFileParser(@TempDir Path temporary) throws Exception {
        var f = fixture();
        Path declaration = temporary.resolve("conda-environment-set.json");
        writeJson(declaration,f.declaration());
        var fromFile = NfcoreHic210Conda.read(declaration,f.request());
        assertEquals(NfcoreHic210Conda.parse(f.declaration(),f.request()).overlay(2,100000000L),
                     fromFile.overlay(2,100000000L));
    }

    @Test void rejectsChangedSourceRecipeRemovedEnvironmentAndDuplicatePrefixes() throws Exception {
        var changed=fixture();
        changed.environments().get(0).put("recipe",List.of("bioconda::bowtie2=2.5"));
        assertThrows(IOException.class, () -> NfcoreHic210Conda.parse(changed.declaration(),changed.request()));
        var absent=fixture();
        absent.environments().remove(0);
        assertThrows(NextflowProcess.Unavailable.class, () -> NfcoreHic210Conda.parse(absent.declaration(),absent.request()));
        var duplicate=fixture();
        duplicate.environments().get(0).put("prefix",duplicate.environments().get(1).get("prefix"));
        assertThrows(IOException.class, () -> NfcoreHic210Conda.parse(duplicate.declaration(),duplicate.request()));
    }

    @Test void rejectsPathDelimitersAndMismatchedActivationHome() throws Exception {
        for (String prefix : List.of("/private/envs/unsafe'quote", "/private/envs/a:b", "/private/envs/a b",
                "/private/envs/../outside", "/private/envs/a$command")) {
            var f=fixture();
            f.environments().get(0).put("prefix",prefix);
            assertThrows(IOException.class, () -> NfcoreHic210Conda.parse(f.declaration(),f.request()));
        }
        var wrong=fixture();
        wrong.declaration().put("conda_home","/an/unrequested/home");
        assertThrows(IOException.class, () -> NfcoreHic210Conda.parse(wrong.declaration(),wrong.request()));
    }

    @Test void rejectsChangedDirectPackageOrChannelEvenWithAnIntactRecipe() throws Exception {
        for (String field : List.of("version","url","metadata_sha256")) {
            var f=fixture();
            var row=f.environments().get(0);
            var original=object(list(row.get("packages")).get(0));
            var changed=new LinkedHashMap<Object,Object>(original);
            changed.put(field,switch (field) {
                case "version" -> "999.0";
                case "url" -> "https://conda.anaconda.org/conda-forge/linux-64/other.conda";
                default -> "broken";
            });
            row.put("packages",List.of(changed));
            assertThrows(IOException.class, () -> NfcoreHic210Conda.parse(f.declaration(),f.request()));
        }
    }
}
