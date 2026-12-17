/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyPlotCliTest {
    @TempDir Path tmp;
    private static final String DATA="id\tp\na\t0.2\nb\t0.1\n";

    private Path command(int code,String mode,String data,String... flags) throws IOException {
        var dir=Files.createTempDirectory(tmp,"cmd");
        var a=dir.resolve("a.tsv");
        if (data!=null) Files.writeString(a,data);
        var b=Files.writeString(dir.resolve("b.tsv"),DATA);
        var output=dir.resolve("out");
        var args=new ArrayList<>(List.of(mode,"--input",a.toString(),"--out",output.toString()));
        if (mode.equals("locus")) args.addAll(List.of("--second",b.toString()));
        args.addAll(List.of(flags));
        var buf=new ByteArrayOutputStream();
        try (var log=new PrintStream(buf)) {
            assertEquals(code,StudyPlotCli.run(args.toArray(String[]::new),log,log),buf::toString);
        }
        if (code!=0) {
            String tag=code==3?"SKIP3":"FAIL2";
            assertTrue(buf.toString().contains(tag));
            if (Files.exists(output)) {
                assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag));
                try (var list=Files.list(output)) {
                    assertTrue(list.noneMatch(p->p.toString().endsWith(".svg") || p.toString().endsWith(".tsv")));
                }
            }
        } else assertTrue(Files.isRegularFile(output.resolve("plot.svg")));
        return output;
    }

    @Test void bothModesHandleMissingFiles() throws Exception {
        command(3,"locus",null);
        command(3,"upset",null);
        command(3,"locus",DATA,"--ld",tmp.resolve("none").toString());
    }
    @Test void wrongOptionsFail() throws Exception {
        command(2,"upset",DATA,"--lead","a");
        command(2,"locus",DATA,"--profile","guess");
        command(2,"other",DATA);
    }
    @Test void incompatibleColumnsFail() throws Exception {
        command(2,"locus","id\tq\na\t0.1\n");
        command(2,"locus",DATA,"--id1","p");
        command(2,"locus",DATA,"--metric1","pvalue");
        command(2,"upset","id\tone\tone\na\t1\t0\n");
    }
    @Test void manifestsIdentifyBothTables() throws Exception {
        Path p=command(0,"locus",DATA);
        var s=Files.readString(p.resolve("manifest.yaml"));
        for (var field:List.of("input_sha256","second_sha256","matched_rows","lead_rule","regional_panels"))
            assertTrue(s.contains(field));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("LD was not supplied"));
    }
    @Test void upsetRoutesThroughTheTransaction() throws Exception {
        Path p=command(0,"upset","id\tA\tB\na\t0\t1\nb\t1\t1\n");
        assertEquals(3,Files.readAllLines(p.resolve("intersections.tsv")).size());
    }
    @Test void invalidDataLeaveNoPartialResults() throws Exception {
        command(2,"locus",DATA+"c\t-1\n");
        command(2,"locus",DATA,"--profile","figure5f");
        command(2,"locus",DATA,"--lead","missing");
        command(2,"upset","id\tA\tB\na\t1\t0\nb\t1\tNA\n");
    }
}
