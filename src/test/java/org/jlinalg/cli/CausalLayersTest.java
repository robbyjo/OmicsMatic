/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CausalLayersTest {
    @TempDir Path dir;
    private static final String HEADER = "seed\tsource\ttarget\tsource_pred_val\ttarget_pred_val\tedge_type\tedge_pred_val\n";
    private static final String BOUNDARIES = """
            \t_s\t0\t1\t0\t1
            _s\t_pert_c0\t1\t1\t1\t1
            _pert_c0\tA\t1\t1\t1\t1
            D\t_meas_c0\t-1\t1\t-1\t1
            """;
    private static final String PATH = """
            C\tD\t1\t-1\t-1\t-1
            B\tC\t-1\t1\t-1\t1
            A\tB\t1\t-1\t-1\t-1
            A\tD\t1\t-1\t1\t1
            """;
    private static final String REVERSE = """
            A\tC\t1\t1\t1\t1
            C\tB\t1\t-1\t-1\t-1
            B\tD\t-1\t-1\t1\t-1
            """;

    private static String block(int seed, String body) {
        var text = new StringBuilder();
        (BOUNDARIES+body).lines().forEach(line -> text.append(seed).append('\t').append(line).append('\n'));
        return text.toString();
    }

    private static String export() {
        var text = new StringBuilder(HEADER);
        for (int i=0;i<100;i++) text.append(block(i,i%2==0 ? PATH : REVERSE));
        return text.toString();
    }

    private Path run(String data, int expected, String hint) throws IOException {
        Path input = dir.resolve(UUID.randomUUID()+".tsv");
        Path target = dir.resolve(UUID.randomUUID().toString());
        if (data != null) Files.writeString(input,data);
        var messages = new ByteArrayOutputStream();
        var stream = new PrintStream(messages);
        int code = CausalFitCli.run(new String[]{"layers","--fits",input.toString(),"--out",target.toString()},
                stream,stream);
        assertEquals(expected,code,messages::toString);
        assertTrue(messages.toString().contains(hint),messages::toString);
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains(hint));
        assertTrue(Files.readString(target.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (code != 0) {
            try (var files = Files.list(target)) {
                assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                        files.map(p -> p.getFileName().toString()).sorted().toList());
            }
        }
        return target;
    }

    @Test void alternatingDirectionsAreAcyclicPerSeedAndUseLongestPaths() throws IOException {
        var out = run(export(),0,"Exported signals only");
        var lines = Files.readAllLines(out.resolve("signal-layers.tsv"));
        assertEquals("seed\tnode\tstate\tlayer\tincoming\toutgoing\tartificial",lines.get(0));
        assertEquals(701,lines.size());
        assertTrue(lines.contains("0\t_s\t1\t0\t0\t1\ttrue"));
        assertTrue(lines.contains("0\tB\t-1\t3\t1\t1\tfalse"));
        assertTrue(lines.contains("0\tD\t-1\t5\t2\t1\tfalse"));
        assertTrue(lines.contains("1\tB\t-1\t4\t1\t1\tfalse"));
        assertTrue(lines.contains("99\t_meas_c0\t1\t6\t1\t0\ttrue"));
        String manifest = Files.readString(out.resolve("manifest.yaml"));
        assertTrue(manifest.contains("signal_layers_verified: true"));
        assertFalse(manifest.contains("flow_bounds_verified"));
    }

    @Test void lateCycleRejectsEntireExport() throws IOException {
        String data = export()+"99\tB\tC\t-1\t1\t-1\t1\n";
        run(data,2,"cycle in selected signals at seed 99");
    }

    @Test void terminalSignalAddsOneLayerAndOpenBoundaryAddsNone() throws IOException {
        var out = run(export()+"99\t_meas_c0\t_t\t1\t1\t1\t1\n99\t_t\t\t1\t0\t0\t1\n",0,"Exported signals only");
        assertTrue(Files.readAllLines(out.resolve("signal-layers.tsv")).contains("99\t_t\t1\t7\t1\t0\ttrue"));
    }

    @Test void zeroOrOppositeTargetSignsAreAllowedWithProperSupport() throws IOException {
        var out = run(export()+"99\tA\tZ\t1\t0\t1\t1\n",0,"Exported signals only");
        assertTrue(Files.readAllLines(out.resolve("signal-layers.tsv")).contains("99\tZ\t0\t3\t1\t0\tfalse"));
    }

    @Test void incompleteDisorderedOrRepeatedSeedsFail() throws IOException {
        String data = export();
        run(data.replace(block(99,REVERSE),""),2,"Incomplete fits.tsv");
        run(data.replace(block(97,REVERSE),""),2,"consecutive seed");
        run(data+block(1,REVERSE),2,"consecutive seed");
        run(data+block(99,REVERSE),2,"repeated directed pair");
    }

    @Test void missingInputSkips() throws IOException {
        run(null,3,"SKIP3");
    }

    @Test void detectInvalidStatesSignsAndBoundaries() throws IOException {
        String data = export();
        run(data.replace("A\tB\t1\t-1\t-1\t-1","A\tB\t1\t1\t-1\t-1"),2,"Inconsistent signed state");
        run(data.replace("A\tB\t1\t-1\t-1\t-1","A\tB\t1\t-1\t-1\t1"),2,"disagrees");
        run(data.replace("A\tB\t1\t-1\t-1\t-1","A\tB\t1\t-1\t-1\t0"),2,"activation or inhibition");
        run(data.replace("_s\t_pert_c0\t","_s\tX\t"),2,"artificial signal");
        run(data.replace("\t_s\t0\t1\t0\t1","\t_s\t0\t1\t0\t-1"),2,"Missing incoming");
        run(data.replace("_meas_c0","_other"),2,"reserved prefixes");
    }

    @Test void oneSignedPriorAcrossSeeds() throws IOException {
        // A different sign and matching transmission still contradict the earlier A -> D observation.
        String changed = PATH.replace("A\tD\t1\t-1\t1\t1","A\tD\t1\t-1\t-1\t-1");
        run(export().replace(block(98,PATH),block(98,changed)),2,"Changed interaction sign");
    }

    @Test void measurementRolesCannotOverlapWithinOrAcrossSeeds() throws IOException {
        run(export()+"99\tA\t_meas_c0\t1\t1\t1\t1\n",2,"Overlapping input and output");
        run(export()+"99\t_pert_c0\tD\t1\t-1\t-1\t-1\n",2,"Overlapping input and output");
        String first = block(0,PATH);
        run(export().replace(first,first+"0\tB\t_meas_c0\t-1\t1\t-1\t1\n")
                +"99\t_pert_c0\tB\t1\t-1\t-1\t-1\n",2,"Overlapping input and output");
    }

    @Test void noRecursionLimitOnLongPaths() throws IOException {
        var body = new StringBuilder("A\tV0\t1\t1\t1\t1\n");
        for (int i=1;i<16000;i++) body.append("V").append(i-1).append("\tV").append(i).append("\t1\t1\t1\t1\n");
        body.append("V15999\tD\t1\t-1\t-1\t-1\n");
        var out = run(export().replace(block(0,PATH),block(0,body.toString())),0,"Exported signals only");
        assertTrue(Files.readAllLines(out.resolve("signal-layers.tsv")).contains("0\tD\t-1\t16003\t1\t1\tfalse"));
    }
}
