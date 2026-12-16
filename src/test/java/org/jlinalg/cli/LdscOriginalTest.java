/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscOriginalTest {
    @TempDir Path dir;

    private Map<String,String> paired() {
        return new HashMap<>(Map.of("sumstats", "one.gz", "sumstats2", "two.gz", "ref-ld-chr", "panel/",
                "w-ld-chr", "weights.@."));
    }

    @Test void preservesDirectoryAndPlaceholderPrefixesAndIndependentIntercepts() throws Exception {
        var opts = paired();
        opts.put("ref-ld-chr", "panel/,annotations.@.");
        opts.put("intercept-h2", "1,1.12"); opts.put("intercept-gencov", "0,-0.23");
        var q = LdscOriginal.request("rg-original", opts);
        String[] paths = q.get("ref-ld-chr").toString().split(",");
        assertTrue(paths[0].endsWith("panel" + File.separator));
        assertTrue(paths[1].endsWith("annotations.@."));
        assertEquals("1.0,1.12", q.get("intercept-h2"));
        assertEquals("0.0,-0.23", q.get("intercept-gencov"));
        assertEquals(200, q.get("n-blocks"));
    }

    @Test void pairsPrevalencePerTraitAndAllowsOnlyMatchedQuantitativeSentinels() throws Exception {
        var opts = paired();
        opts.put("samp-prev", ".25,nan"); opts.put("pop-prev", ".1,nan");
        assertEquals("0.25,nan", LdscOriginal.request("rg-original", opts).get("samp-prev"));
        opts.put("pop-prev", "nan,.1");
        assertThrows(IOException.class, () -> LdscOriginal.request("rg-original", opts));
        opts.put("pop-prev", "1.1,nan");
        assertThrows(IOException.class, () -> LdscOriginal.request("rg-original", opts));
    }

    @Test void rejectsConflictingReferencesAndUnidentifiedModelConstraints() {
        var opts = paired();
        opts.put("ref-ld", "whole"); assertThrows(IOException.class, () -> LdscOriginal.request("rg-original", opts));
        opts.remove("ref-ld"); opts.put("no-intercept", "true"); opts.put("two-step", "30");
        assertThrows(IOException.class, () -> LdscOriginal.request("rg-original", opts));
        opts.remove("two-step"); opts.remove("no-intercept"); opts.put("w-ld-chr", "a,b");
        assertThrows(IOException.class, () -> LdscOriginal.request("rg-original", opts));
        opts.put("w-ld-chr", "a"); opts.put("intercept-h2", "1");
        assertThrows(IOException.class, () -> LdscOriginal.request("rg-original", opts));
    }

    @Test void detectsMissingRuntimeAndRemovesPrivateTransport() throws Exception {
        var opts = paired(); opts.remove("sumstats2");
        opts.put("ldsc", Files.writeString(dir.resolve("ldsc.py"), "# placeholder").toString());
        opts.put("sumstats", Files.writeString(dir.resolve("trait.tsv"), "SNP Z N\n").toString());
        opts.put("python", dir.resolve("missing-python").toString());
        var ex = assertThrows(VariantScoreAnalysis.Unavailable.class, () ->
                LdscOriginal.run("h2-original", opts, dir, new HashMap<>(), new ArrayList<>()));
        assertTrue(ex.getMessage().contains("Cannot start"));
        assertFalse(Files.exists(dir.resolve("request.json")));
        assertFalse(Files.exists(dir.resolve("worker.py")));
    }
}
