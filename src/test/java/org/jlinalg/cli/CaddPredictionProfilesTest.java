/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class CaddPredictionProfilesTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path directory;
    @Test void completePinnedOriginalSourceAndRuntimePopulations() throws Exception {
        assertEquals(47,CaddPredictionProfiles.sourceFiles().size());
        assertTrue(CaddPredictionProfiles.sourceFiles().containsKey("Snakefile"));
        assertEquals(316,CaddPredictionProfiles.packages("science").size());
        assertEquals(91,CaddPredictionProfiles.packages("engine").size());
        assertEquals(90,CaddPredictionProfiles.packages("manager").size());
        assertThrows(IOException.class,()->CaddPredictionProfiles.packages("substitute"));
    }
    @Test void assemblyAndFullFeatureCountsCannotBeSubstituted() throws Exception {
        assertEquals(1029,integer(CaddPredictionProfiles.assembly("GRCh37").get("features"),1,10000));
        assertEquals(1028,integer(CaddPredictionProfiles.assembly("GRCh38").get("features"),1,10000));
        for(String invalid:List.of("hg19","hg38","GRCh36","GRCh38 "))
            assertThrows(NextflowProcess.Unavailable.class,()->CaddPredictionProfiles.assembly(invalid));
        assertNotEquals(CaddPredictionProfiles.configuration("GRCh38",true),CaddPredictionProfiles.configuration("GRCh38",false));
    }
    @Test void changedAndMissingPackagedResourcesAreRefused() throws Exception {
        assertThrows(IOException.class,()->CaddPredictionProfiles.resource("PROFILES.json",new Pin(1,"0".repeat(64))));
        assertThrows(NextflowProcess.Unavailable.class,()->CaddPredictionProfiles.resource("absent",CaddPredictionProfiles.PROFILE));
        assertEquals(CaddPredictionProfiles.IMAGES.bytes(),CaddPredictionProfiles.resource("IMAGES.json",CaddPredictionProfiles.IMAGES).length);
    }
    Map<String,Object> synthetic() throws Exception {
        var result=new LinkedHashMap<String,Object>();var spec=CaddPredictionProfiles.assembly("GRCh38");
        result.put("assembly","GRCh38");result.put("features",1028);
        result.put("source_model_sha256",fingerprint(spec.get("model_pin"),1000000000).sha256());
        result.put("with_mean",false);result.put("with_std",true);result.put("copy",false);result.put("intercept","0x0.0p0");
        for(String name:List.of("coefficients","scales","means","variances"))result.put(name,Collections.nCopies(1028,"0x0.0p0"));
        return result;
    }
    void refused(Map<String,Object> model) throws Exception {
        Path file=directory.resolve(UUID.randomUUID()+".json");Files.writeString(file,NextflowJson.json(model));
        assertThrows(IOException.class,()->CaddPredictionProfiles.model(file,"GRCh38"));
    }
    @Test void correctDimensionsAndClaimedPickleHashDoNotAdmitInventedModelWeights() throws Exception {
        refused(synthetic()); // Every complete original array must also match its independently pinned bytes.
        var shortModel=synthetic();shortModel.put("coefficients",List.of("0x0.0p0"));refused(shortModel);
        var nonfinite=synthetic();nonfinite.put("coefficients",Collections.nCopies(1028,"NaN"));refused(nonfinite);
    }
    @Test void alteredSourceAssemblyScalerAndExtraFieldsCannotAdmitModel() throws Exception {
        for(String key:List.of("assembly","source_model_sha256","with_mean","with_std","copy","extra")) {
            var changed=synthetic();changed.put(key,switch(key){case "assembly"->"GRCh37";case "source_model_sha256"->"0".repeat(64);case "with_mean","copy"->true;case "with_std"->false;default->"unexpected";});
            refused(changed);
        }
    }
}
