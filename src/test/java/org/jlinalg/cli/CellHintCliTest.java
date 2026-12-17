/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class CellHintCliTest {
    @TempDir Path tmp;
    private static final String CELLS="001\tA\tNA\t1\t-2\n002\tA\tNA\t3\t4\n"
            +"003\tB\tEarly cells\t1\t2\n004\tB\tLate\t3\t4\n";

    private Path run(int code,String rows,String... extra) throws Exception {
        Path input=Files.writeString(tmp.resolve("cells.tsv"),"cell\tdataset\tlabel\tx\ty\n"+rows);
        Path out=tmp.resolve("result");
        var args=new ArrayList<>(List.of(extra.length==0?"prepare":"harmonize",
                "--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(code,CellHintCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            String tag=code==3?"SKIP3":"FAIL2";
            assertTrue(bytes.toString().contains(tag));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            try (var entries=Files.list(out)) {
                assertFalse(entries.anyMatch(p->p.toString().endsWith(".tsv") || p.toString().endsWith(".png")));
            }
        }
        return out;
    }

    @Test void summarizesJointCoordinatesWithoutChangingIdentifiers() throws Exception {
        Path out=run(0,CELLS);
        assertEquals(List.of("dataset\tlabel\tcount\tx\ty","A\tNA\t2\t2.0\t1.0",
                "B\tEarly cells\t1\t1.0\t2.0","B\tLate\t1\t3.0\t4.0"),Files.readAllLines(out.resolve("centroids.tsv")));
        assertEquals("001\tA\tNA\t1.0\t-2.0",Files.readAllLines(out.resolve("cells.tsv")).get(1));
    }

    @Test void rejectsDuplicateCellsAcrossSources() throws Exception {
        run(2,CELLS.replace("004","001"));
    }
    @Test void rejectsDegenerateStudyCount() throws Exception {
        run(2,CELLS.replace("\tB\t","\tA\t"));
    }
    @Test void rejectsReservedNames() throws Exception {
        run(2,CELLS.replace("Early cells","UNRESOLVED"));
    }
    @Test void rejectsNonfiniteEmbedding() throws Exception {
        run(2,CELLS.replace("-2","NaN"));
    }
    @Test void missingProviderLeavesNoPartialResults() throws Exception {
        run(3,CELLS,"--python",tmp.resolve("not-installed.exe").toString());
    }
}
