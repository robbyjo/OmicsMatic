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

class PegasusCliTest {
    @TempDir Path root;

    private int run(String op, String folder, String... flags) {
        var args = new ArrayList<>(List.of("pegasus",op,"--out",root.resolve(folder).toString()));
        args.addAll(List.of(flags));
        try (var output = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),output,output);
        }
    }
    private void warning(String folder, String text) throws Exception {
        assertTrue(Files.readString(root.resolve(folder).resolve("WARNINGS.md")).contains(text));
        assertFalse(Files.exists(root.resolve(folder).resolve("data.h5ad")));
    }
    @Test void topLevelHelpEnumeratesEachStudyOperationAndTheNativeCommand() {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(0,JLinAlgCli.run(new String[]{"pegasus","--help"},stream,stream));
        }
        for (String name : List.of("qc-original","normalize-original","pca-original","atlas-original",
                "signature-original","doublets-original","r045-original","cluster-original","log-norm")) assertTrue(bytes.toString().contains(name));
    }
    @Test void missingInterpreterLeavesRecoverableSkip() throws Exception {
        Path input = Files.writeString(root.resolve("input.h5ad"),"dependency preflight");
        assertEquals(3,run("qc-original","skip","--input",input.toString(),"--python",root.resolve("missing.exe").toString()));
        warning("skip","SKIP3");
    }
    @Test void unavailableInputReportsExactPath() throws Exception {
        Path input = root.resolve("absent.h5ad");
        assertEquals(3,run("pca-original","skip-input","--input",input.toString()));
        warning("skip-input",input.toString());
    }
    @Test void filtersRejectInvalidPercentOrFlag() throws Exception {
        assertEquals(2,run("qc-original","percent","--percent-mito","101"));
        warning("percent","between 0 and 100");
        assertEquals(2,run("qc-original","filter","--filter","maybe"));
        warning("filter","requires true or false");
    }
    @Test void clusterMethodsAndStudyAdaptationAreExplicit() throws Exception {
        assertEquals(2,run("cluster-original","method","--method","unknown"));
        warning("method","--method");
        assertEquals(2,run("r045-original","study","--hvf-mode","auto"));
        warning("study","--hvf-mode");
        assertEquals(2,run("cluster-original","conflict","--method","leiden","--top-features","200","--no-hvf","true"));
        warning("conflict","Omit --top-features");
    }
    @Test void doubletRateAndSignaturePanelRequireValidValues() throws Exception {
        assertEquals(2,run("doublets-original","rate","--expected-rate","1"));
        warning("rate","--expected-rate");
        assertEquals(2,run("signature-original","panel","--signature","unknown"));
        warning("panel","--signature");
    }
    @Test void studyClusterRequiresPinnedRuntimeAndSingleH5ad() throws Exception {
        assertEquals(2,run("cluster-original","version","--method","leiden","--expected-version","9.9"));
        warning("version","1.5.0");
        Path input = Files.writeString(root.resolve("wrong.mtx"),"wrong file");
        assertEquals(2,run("qc-original","format","--input",input.toString()));
        warning("format","single RNA H5AD");
    }
}
