/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AnnDataCliTest {
    @TempDir Path root;
    private int run(String op, String name, String... options) {
        var args = new ArrayList<>(List.of(op, "--out", root.resolve(name).toString()));
        args.addAll(List.of(options));
        try (var out = new PrintStream(new ByteArrayOutputStream())) {
            return AnnDataCli.run(args.toArray(String[]::new), out, out);
        }
    }
    private String warnings(String dir) throws Exception {
        return Files.readString(root.resolve(dir).resolve("WARNINGS.md"));
    }
    @Test void missingRuntimeLeavesExplicitSkipAndNoScientificObject() throws Exception {
        Path input = Files.writeString(root.resolve("input.h5ad"), "placeholder for dependency preflight");
        assertEquals(3, run("roundtrip-original","result","--input",input.toString(),"--python",root.resolve("missing.exe").toString()));
        assertTrue(warnings("result").contains("Supply --python"));
        assertFalse(Files.exists(root.resolve("result/data.h5ad")));
    }
    @Test void manifestDetectsDuplicateKeysAndResolvesRelativeMembers() throws Exception {
        Files.writeString(root.resolve("a.h5ad"),"preflight example");
        Path list = Files.writeString(root.resolve("inputs.tsv"), "key\tpath\nfirst\ta.h5ad\nfirst\ta.h5ad\n");
        assertEquals(2, run("concat-original","duplicates","--inputs",list.toString()));
        assertTrue(warnings("duplicates").contains("Duplicate input manifest key"));
        Files.writeString(list,"key\tpath\nA\ta.h5ad\nB\tabsent.h5ad\n");
        assertEquals(3,run("concat-original","absent","--inputs",list.toString()));
        assertTrue(warnings("absent").contains("absent.h5ad"));
    }
    @Test void rejectsLegacyOnlyOptionMismatchBeforeReadingInputs() throws Exception {
        assertEquals(2,run("concat-original","wrong","--api","legacy","--merge","same"));
        assertTrue(warnings("wrong").contains("does not accept"));
        assertEquals(2,run("roundtrip-original","encoding","--compression","jpeg"));
        assertTrue(warnings("encoding").contains("compression"));
    }
    @Test void helpListsBothApisAndCreationSchema() {
        var bytes=new ByteArrayOutputStream();
        try(var out=new PrintStream(bytes)) {
            assertEquals(0,JLinAlgCli.run(new String[]{"anndata", "--help"},out,out));
        }
        for(String key:List.of("create-original","roundtrip-original","concat-original","subset-original",
                "align-reference-original","--api modern|legacy","--obs-numeric","--spatial-columns")) assertTrue(bytes.toString().contains(key));
    }

    @Test void rejectsIncompatibleSubsetFlagsBeforeStartingPython() throws Exception {
        Path input = Files.writeString(root.resolve("input.h5ad"), "preflight");
        assertEquals(2, run("subset-original", "bad-flags", "--input", input.toString(),
                "--p021-autosomal", "--use-raw"));
        assertTrue(warnings("bad-flags").contains("omit --genes and --use-raw"));
        assertFalse(Files.exists(root.resolve("bad-flags/data.h5ad")));
    }

    @Test void missingAtlasNamesTheRequiredFileAndLeavesNoResult() throws Exception {
        Path input = Files.writeString(root.resolve("query.h5ad"), "preflight");
        Path missing = root.resolve("missing-atlas.h5ad");
        assertEquals(3, run("align-reference-original", "missing-reference",
                "--input", input.toString(), "--reference", missing.toString()));
        assertTrue(warnings("missing-reference").contains(missing.toString()));
        assertFalse(Files.exists(root.resolve("missing-reference/data.h5ad")));
    }
}
