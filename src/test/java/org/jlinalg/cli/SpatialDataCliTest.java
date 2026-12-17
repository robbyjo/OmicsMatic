/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SpatialDataCliTest {
    @TempDir Path root;
    private static final String CELLS="aa-1\t3\t6\nbb-1\t2\t4\ncc-1\t1\t18\ndd-1\t0\t0\n";
    private static final String TYPES="aa\tAST\nbb\tEND\ndd\tEND\n";
    private Path run(int expected,String data,String annotations,String... options) throws Exception {
        var folder=root.resolve("out");
        var counts=Files.writeString(root.resolve("counts.tsv"),"cell_id\tgene_count\ttotal_count\n"+data);
        var types=Files.writeString(root.resolve("types.tsv"),"cellid\tcelltype\n"+annotations);
        var args=new ArrayList<>(List.of("expression","--counts",counts.toString(),"--annotations",types.toString(),
                "--cell-type","END","--out",folder.toString()));
        args.addAll(List.of(options));
        return check(expected,args,folder);
    }
    private Path check(int expected,List<String> args,Path folder) throws Exception {
        try (var p=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(expected, SpatialDataCli.run(args.toArray(String[]::new),p,p));
        }
        assertTrue(Files.isRegularFile(folder.resolve("analysis-status.json")));
        if (expected!=0) {
            assertTrue(Files.readString(folder.resolve("WARNINGS.md")).contains(expected==3?"SKIP3":"FAIL2"));
            for (String file:List.of("expression.tsv","locations.png","transcripts.tsv","expression.png"))
                assertFalse(Files.exists(folder.resolve(file)));
        }
        return folder;
    }
    @Test void medianBeforeMasking() throws Exception {
        Path result=run(0,CELLS,TYPES);
        try (var table=AnalysisFileSupport.open(result.resolve("expression.tsv"),"displayed")) {
            var rows=table.getRecords();
            assertEquals(4,rows.size());
            assertEquals(Math.log(4),Double.parseDouble(rows.get(0).get("log1p_normalized")),1e-14);
            assertEquals(0,Double.parseDouble(rows.get(0).get("displayed")));
            assertEquals(Math.log(4),Double.parseDouble(rows.get(1).get("displayed")),1e-14);
            assertEquals("NA",rows.get(2).get("cell_type"));
            assertEquals(0,Double.parseDouble(rows.get(2).get("displayed")));
            assertEquals(0,Double.parseDouble(rows.get(3).get("log1p_normalized")));
        }
        var warnings=Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("zero-total") && warnings.contains("no assigned type"));
    }
    @Test void evenTotalMedianAndFirstLabel() throws Exception {
        Path result=run(0,"aa-1\t3\t6\nbb-1\t4\t9\n",TYPES+"bb\tMIC\n","--duplicates","first");
        try (var table=AnalysisFileSupport.open(result.resolve("expression.tsv"),"displayed")) {
            var r=table.getRecords().get(1);
            assertEquals("END",r.get("cell_type"));
            assertEquals(Math.log1p(4*7.5/9),Double.parseDouble(r.get("displayed")),1e-14);
        }
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("conflicting"));
    }
    @Test void identicalRepeatedMappingAllowed() throws Exception { run(0,CELLS,TYPES+"bb\tEND\n"); }
    @Test void conflictingLabelRequiresChoice() throws Exception { run(2,CELLS,TYPES+"bb\tMIC\n"); }
    @Test void emptyCells() throws Exception { run(2,"dd-1\t0\t0\n",TYPES); }
    @Test void noTarget() throws Exception { run(2,CELLS,"bb\tAST\n"); }
    @Test void invalidCount() throws Exception { run(2,"bb-1\t2\t1\n",TYPES); }
    @Test void repeatedCell() throws Exception { run(2,CELLS+"aa-1\t3\t6\n",TYPES); }
    @Test void noInterpreter() throws Exception {
        var folder=root.resolve("out");
        var types=Files.writeString(root.resolve("types.tsv"),"cellid\tcelltype\n"+TYPES);
        check(3,List.of("slide","--mode","cell","--cell-type","END","--gene","G","--annotations",types.toString(),
                "--zarr","absent","--out",folder.toString()),folder);
    }
    @Test void noStore() throws Exception {
        var folder=root.resolve("out");
        var types=Files.writeString(root.resolve("types.tsv"),"cellid\tcelltype\n"+TYPES);
        check(3,List.of("slide","--mode","nucleus","--cell-type","END","--gene","G","--annotations",types.toString(),
                "--zarr",root.resolve("absent").toString(),"--python",types.toString(),"--out",folder.toString()),folder);
    }
}
