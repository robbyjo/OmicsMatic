/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static java.nio.charset.StandardCharsets.UTF_8;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScanpyDensityCliTest {
    @TempDir Path dir;
    private static final String TABLE = "cell\tA\tB\nc\t0\t1\nd\t1\t3\na\t0\t2\nb\t5\t0\n";
    private static final String GROUPS = "cell\tA\tg\tB\nc\t0\tNA\t1\nd\t1\tNA\t3\na\t0\tNA\t2\nb\t5\tNA\t0\n"
            + "u\t0\t\t1\nv\t2\tother\t4\n";

    private String run(int code, String... opts) {
        var args = new ArrayList<>(List.of("embedding-density"));
        args.addAll(Arrays.asList(opts));
        var bytes = new ByteArrayOutputStream();
        var stream = new PrintStream(bytes,true,UTF_8);
        int actual = ScanpyWorkflowCli.run(args.toArray(String[]::new),stream,stream);
        String text = bytes.toString(UTF_8);
        assertEquals(code,actual,text);
        return text;
    }

    private Path test(int code, String name, String content, String... extra) throws Exception {
        Path file = Files.writeString(dir.resolve(name + ".tsv"),content);
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--coordinates",file.toString(),"--out",out.toString()));
        args.addAll(Arrays.asList(extra));
        String message = run(code,args.toArray(String[]::new));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(message.contains("FAIL2"));
            assertFalse(Files.exists(out.resolve("density.tsv")));
            assertFalse(Files.exists(out.resolve("groups.tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
        }
        return out;
    }

    @Test void pooledAndExistingDestination() throws Exception {
        assertTrue(run(0,"--help").contains("--components"));
        Path out = test(0,"case",TABLE);
        String params = Files.readString(out.resolve("params.json"));
        assertTrue(params.contains("\"key\":\"umap_density\""));
        assertTrue(params.contains("\"covariate\":null"));
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
        List<String> rows = Files.readAllLines(out.resolve("density.tsv"));
        assertEquals(List.of("cell","c","d","a","b"),rows.stream().map(s -> s.split("\t")[0]).toList());
        assertEquals(0.6772497585892198,Double.parseDouble(rows.get(1).split("\t")[3]),1e-12);
        run(2,"--coordinates",dir.resolve("case.tsv").toString(),"--out",out.toString());
        assertEquals(rows,Files.readAllLines(out.resolve("density.tsv")));
    }

    @Test void missingIsDifferentFromNAAndUnused() throws Exception {
        Path levels = Files.writeString(dir.resolve("levels"),"category\nunused\nNA\nother\n");
        Path out = test(0,"modern",GROUPS,"--groupby","g","--categories",levels.toString());
        var rows = Files.readAllLines(out.resolve("density.tsv"));
        assertTrue(rows.get(1).startsWith("c\tNA\t"));
        assertEquals("u\t\tNaN\t0.0\tUNASSIGNED",rows.get(5));
        assertEquals("v\tother\tNaN\tNaN\tTOO_FEW",rows.get(6));
        var info = Files.readAllLines(out.resolve("groups.tsv"));
        assertEquals(4,info.size());
        assertTrue(info.get(1).startsWith("0\tunused\t0\t"));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("UNASSIGNED") && warning.contains("unused") && !warning.contains("NO_RESULT"));
        test(2,"legacy",GROUPS,"--groupby","g","--profile","1.10.4");
        test(2,"absent",GROUPS,"--groupby","g","--categories",
                Files.writeString(dir.resolve("partial"),"category\nNA\n").toString());
    }

    @Test void diffmapAndAliases() throws Exception {
        String three = TABLE.replace("cell\tA","cell\tDC0\tA").replaceAll("\n([a-z])\t","\n$1\t7\t");
        Path out = test(0,"diff",three,"--basis","DiffMap","--key-added","custom");
        String params = Files.readString(out.resolve("params.json"));
        assertTrue(params.contains("\"key\":\"custom\""));
        assertTrue(params.contains("\"zero_based_columns\":[1,2]"));
        Path alt = test(0,"alias",three,"--basis","FA","--components","-1,0","--profile","1.10.4");
        assertTrue(Files.readString(alt.resolve("params.json")).contains("draw_graph_fa_density"));
        assertEquals(-1,Files.mismatch(out.resolve("density.tsv"),alt.resolve("density.tsv")));
        test(2,"short",TABLE,"--basis","diffmap");
        test(2,"overflow",TABLE,"--components","-2147483648,1");
    }

    @Test void gzipAndSingular() throws Exception {
        Path gz = dir.resolve("case.gz"), out = dir.resolve("output");
        try (var z = new GZIPOutputStream(Files.newOutputStream(gz))) { z.write(TABLE.getBytes(UTF_8)); }
        String text = run(0,"--coordinates",gz.toString(),"--out",out.toString(),"--components","1,1");
        assertTrue(text.contains("SINGULAR") && text.contains("NO_RESULT"));
        assertTrue(Files.readString(out.resolve("density.tsv")).contains("NaN\tNaN\tSINGULAR"));
        test(2,"legacy",TABLE,"--profile","1.10.4","--components","2,2");
    }

    @Test void unavailableInputAndInvalidData() throws Exception {
        String absent = dir.resolve("absent").toString();
        assertTrue(run(3,"--h5ad",absent,"--out",dir.resolve("skip").toString()).contains("SKIP3"));
        test(2,"both",TABLE,"--h5ad",absent);
        test(2,"invalid",TABLE,"--profile","latest");
        test(2,"dup",TABLE.replace("d\t1","c\t1"));
        test(2,"numeric",TABLE.replace("5\t0","NaN\t0"));
        test(2,"one",TABLE,"--components","2");
        test(2,"extra",TABLE,"--components","1,2,3");
        test(2,"bad",TABLE,"--groupby","batch");
        test(2,"header",TABLE.replace("\tB","\tA"));
        test(2,"unknown",TABLE,"--categories",absent);
    }
}
