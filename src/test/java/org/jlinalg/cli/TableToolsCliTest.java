/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TableToolsCliTest {
    @TempDir Path tmp;
    private static final String DATA="k\tv\nA\t2\nB\t5\n";

    private Path run(int code,String mode,String data,String other,String... flags) throws IOException {
        Path dir=Files.createTempDirectory(tmp,"call");
        Path input=dir.resolve("first");
        Path dest=dir.resolve("new");
        if (data!=null) Files.writeString(input,data);
        var args=new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",dest.toString()));
        if (other!=null) args.addAll(List.of("--second",Files.writeString(dir.resolve("second"),other).toString()));
        args.addAll(List.of(flags));
        var buffer=new ByteArrayOutputStream();
        try (var log=new PrintStream(buffer)) {
            assertEquals(code,TableToolsCli.run(args.toArray(String[]::new),log,log),buffer::toString);
        }
        assertEquals(code==0,Files.exists(dest.resolve("table.tsv")));
        if (code!=0) {
            String tag=code==3?"SKIP3":"FAIL2";
            assertTrue(buffer.toString().contains(tag));
            if (Files.exists(dest)) assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(tag));
        }
        return dest;
    }

    @Test void alternateByPositionAndMatchColumnsByName() throws Exception {
        var dest=run(0,"bind",DATA,"v\tk\n-2\tA\n-5\tB\n","--order","alternate","--id-col","group","--labels","A,B");
        var frame=TableFrame.read(dest.resolve("table.tsv"));
        assertEquals(List.of("group","k","v"),frame.names());
        assertEquals(List.of(List.of("A","A","2"),List.of("B","A","-2"),List.of("A","B","5"),
                List.of("B","B","-5")),frame.rows());
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("position"));
    }
    @Test void fillUnionIsExplicit() throws Exception {
        String b="x\tk\n2\tB\n";
        run(2,"bind",DATA,b);
        Path p=run(0,"bind",DATA,b,"--fill","true");
        var r=TableFrame.read(p.resolve("table.tsv"));
        assertEquals(List.of("k","v","x"),r.names());
        assertEquals(List.of("B","NA","2"),r.rows().get(2));
    }
    @Test void badBindingFailsWithoutPartialData() throws Exception {
        run(2,"bind",DATA,"k\tv\nA\t1\n","--order","alternate");
        run(2,"bind",DATA,DATA,"--labels","A,B");
        run(2,"bind",DATA,DATA,"--id-col","v");
        run(2,"bind",DATA,DATA,"--fill","sometimes");
        run(2,"bind",DATA,DATA,"--id-col","group","--labels","x,x");
    }
    @Test void renameUsesOriginalPositions() throws Exception {
        var p=run(0,"rename",DATA,null,"--columns","v,k","--to","k,v");
        assertEquals(List.of("v","k"),TableFrame.read(p.resolve("table.tsv")).names());
        run(2,"rename",DATA,null,"--columns","k","--to","v");
        run(2,"rename",DATA,null,"--columns","k,v","--to","x");
    }
    @Test void missingReaderOrInputIsSkipped() throws Exception {
        run(3,"import",DATA,null,"--reader","readxl","--rscript",tmp.resolve("absent").toString());
        run(3,"join",DATA,null,"--by","k","--second",tmp.resolve("absent").toString());
        run(3,"longer",null,null,"--columns","v");
    }
    @Test void rejectsUnrelatedOptionsAndBadInputs() throws Exception {
        run(2,"join",DATA,DATA,"--by","k","--axis","columns");
        run(2,"stats",DATA,null,"--columns","k");
        run(2,"unknown",DATA,null);
        run(2,"longer","k\tv\nA\t2\t3\n",null,"--columns","v");
        run(2,"wider","k\tk\nA\tB\n",null);
    }
}
