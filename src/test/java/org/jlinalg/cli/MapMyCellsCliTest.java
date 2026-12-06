/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MapMyCellsCliTest {
    @TempDir Path temp;
    private String log;
    private int run(String... args) {
        String[] cmd = new String[args.length+1];
        cmd[0] = "mapmycells";
        System.arraycopy(args,0,cmd,1,args.length);
        var text = new ByteArrayOutputStream();
        try (var out = new PrintStream(text)) {
            int code = JLinAlgCli.run(cmd,out,out);
            log = text.toString(StandardCharsets.UTF_8);
            return code;
        }
    }

    @Test void mapsThePinnedRawAndProcessedRequestFields() {
        var spec = MapMyCellsCli.configuration(Map.of());
        Map<?,?> a = (Map<?,?>)spec.get("type_assignment");
        assertEquals(100,a.get("bootstrap_iteration"));
        assertEquals(0.5,a.get("bootstrap_factor"));
        assertEquals(new BigInteger("11235813"),a.get("rng_seed"));
        assertEquals("raw",a.get("normalization"));
        assertEquals(4,a.get("n_processors"));
        assertFalse(spec.containsKey("drop_level"));
        var opts = new HashMap<String,String>();
        opts.put("normalization","log2CPM");opts.put("drop-level","CCN20230722_SUPT");
        opts.put("gene-id-column","Ensembl");opts.put("map-to-ensembl","true");opts.put("processors","1");
        opts.put("bootstrap-iterations","1");opts.put("bootstrap-factor","1");opts.put("min-markers","3");
        opts.put("runners-up","0");opts.put("seed","18446744073709551619");
        var cfg = MapMyCellsCli.configuration(opts);
        a = (Map<?,?>)cfg.get("type_assignment");
        assertEquals(new BigInteger("18446744073709551619"),a.get("rng_seed"));
        assertEquals("log2CPM",a.get("normalization"));assertEquals(1,a.get("bootstrap_iteration"));
        assertEquals(0,a.get("n_runners_up"));assertEquals(3,a.get("min_markers"));
        assertEquals("CCN20230722_SUPT",cfg.get("drop_level"));
        assertEquals("Ensembl",cfg.get("query_gene_id_col"));assertEquals(true,cfg.get("map_to_ensembl"));
    }

    @Test void rejectsInvalidScientificSettingsAndDescribesHowToRun() {
        for (var invalid : Arrays.asList(Map.of("bootstrap-iterations","0"),Map.of("bootstrap-factor","0"),
                Map.of("bootstrap-factor","NaN"),Map.of("normalization","counts"),Map.of("seed","-1"),
                Map.of("processors","0"),Map.of("map-to-ensembl","maybe"))) {
            assertThrows(IllegalArgumentException.class,()->MapMyCellsCli.configuration(invalid));
        }
        assertEquals(0,run("--help"));assertTrue(log.contains("CCN20230722_SUPT"));
        assertEquals(0,run("--version"));assertTrue(log.contains("1.5.5"));
        assertEquals(2,run("map","--whatever","1"));assertTrue(log.contains("FAIL2"));
    }

    @Test void missingQueryIsSkippedAndAnExistingOutputIsPreserved() throws Exception {
        Path result = temp.resolve("no_data");
        String[] args = {"map","--query",temp.resolve("missing.h5ad").toString(),"--reference","absent.h5",
                "--markers","absent.json","--out",result.toString()};
        assertEquals(3,run(args),log);
        String warning = Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(warning.contains("SKIP3"));assertTrue(warning.contains("missing.h5ad"));
        assertFalse(Files.exists(result.resolve("mapping.json")));
        assertEquals(2,run(args),log);assertTrue(log.contains("already exists"));
        assertEquals(warning,Files.readString(result.resolve("WARNINGS.md")));
    }

    @Test void preservesUpstreamExceptionWhenCleanupIsTheFinalLogLine() throws Exception {
        Path logFile = Files.writeString(temp.resolve("runtime.log"),"Traceback...\nFILE TRACKER: cleaning up\n");
        Files.writeString(temp.resolve("upstream-error.json"),"{\"type\":\"RuntimeError\",\"message\":\"No shared marker genes\"}");
        assertEquals("RuntimeError: No shared marker genes",MapMyCellsCli.upstreamProblem(temp,logFile));
        Files.delete(temp.resolve("upstream-error.json"));
        assertEquals("FILE TRACKER: cleaning up",MapMyCellsCli.upstreamProblem(temp,logFile));
    }

    @Test void absentInterpreterIsAnActionableSkipBeforeOpeningScientificInputs() throws Exception {
        Path source = Files.writeString(temp.resolve("supplied"),"original");
        Path result = temp.resolve("no_runtime");
        String p = source.toString();
        assertEquals(3,run("map","--query",p,"--reference",p,"--markers",p,"--python",temp.resolve("missing-python").toString(),
                "--out",result.toString()),log);
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("Cannot start"));
        assertFalse(Files.exists(result.resolve("assignments.tsv")));
        assertEquals("original",Files.readString(source));
    }
}
