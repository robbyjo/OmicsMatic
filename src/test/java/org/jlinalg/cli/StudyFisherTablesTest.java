/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class StudyFisherTablesTest {
    @TempDir Path tmp;
    private Path dest;
    private String log;
    private static final String HEADER="TABLE\tROW\tCOLUMN\tCOUNT\n";
    private static final String DATA="B\tx\tc\t1\nB\ty\td\t3\nB\ty\tc\t11\nB\tx\td\t9\n";

    private int invoke(String data,String... more) throws IOException {
        String id=UUID.randomUUID().toString();
        dest=tmp.resolve(id);
        Path pin=tmp.resolve(id+".tsv.gz");
        if (data!=null) try (var z=new GZIPOutputStream(Files.newOutputStream(pin))) {
            z.write(data.getBytes(UTF_8));
        }
        var args=new ArrayList<>(List.of("fisher-table","--input",pin.toString(),"--out",dest.toString()));
        args.addAll(List.of(more));
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes,true,UTF_8)) {
            int rc=StudyStatsCli.run(args.toArray(String[]::new),stream,stream);
            log=bytes.toString(UTF_8);
            return rc;
        }
    }

    private List<String> rows(String name) throws IOException {
        return Files.readAllLines(dest.resolve(name+".tsv"));
    }

    private void noOutput() {
        for (String name:List.of("weights","fisher","work"))
            assertFalse(Files.exists(dest.resolve(name+".tsv")),log);
    }

    @Test void gzipShuffledCellsAndFirstAppearanceOrder() throws Exception {
        String a="A\t1\tx\t1\nA\t2\ty\t1\nA\t1\ty\t0\nA\t2\tx\t0\n";
        assertEquals(0,invoke(HEADER+DATA+a),log);
        assertEquals(List.of("TABLE\tTAIL\tOBSERVED\tDENOMINATOR","B\t7462\t3640\t2704156","A\t2\t1\t2"),rows("weights"));
        var row=rows("fisher").get(1).split("\t");
        assertEquals("OK",row[8]);
        assertEquals("24",row[3]);
        assertEquals(7462.0/2704156,Double.parseDouble(row[4]),1e-17);
        assertEquals(3640.0/2704156,Double.parseDouble(row[6]),1e-17);
    }

    @Test void zeroMarginsAreVisibleAndUninformativeRowsNeverHavePValues() throws Exception {
        String zero="B\tz\tc\t0\nB\tz\td\t0\n";
        String degenerate=DATA.replace("B","A").replace("\t11\n","\t0\n").replace("\t3\n","\t0\n");
        assertEquals(0,invoke(HEADER+DATA+zero+degenerate),log);
        assertTrue(rows("fisher").get(1).startsWith("B\t3\t2\t24\t"));
        assertTrue(rows("work").get(1).startsWith("B\t2\t2\t"));
        assertEquals("A\t2\t2\t10\tNA\tNA\tNA\tNA\tNO_RESULT",rows("fisher").get(2));
        assertEquals("A\tNA\tNA\tNA",rows("weights").get(2));
        assertTrue(log.contains("NO_RESULT") && log.contains("all-zero margin"),log);
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void malformedOrMissingCellsNeverBecomeImplicitZeros() throws Exception {
        String partial=DATA.replace("B","A").replace("A\tx\td\t9\n","");
        assertEquals(2,invoke(HEADER+DATA+partial),log);
        assertTrue(log.contains("explicit zeros"),log);
        noOutput();
        for (String s:List.of(HEADER,DATA,HEADER+DATA+DATA,HEADER+DATA.replace("B\tx","B\t "),
                HEADER+DATA.replace("11","01"),HEADER+DATA.replace("11","1.1"),
                HEADER+DATA.replace("11","-1"),HEADER+DATA.replace("11","NA"))) {
            assertEquals(2,invoke(s),log);
            noOutput();
        }
    }

    @Test void unavailableAndInvalidRequestsHaveDistinctExitCodes() throws Exception {
        assertEquals(3,invoke(null),log);
        noOutput();
        assertEquals(2,invoke(HEADER+DATA,"--max-work","0"),log);
        noOutput();
        assertEquals(3,invoke(HEADER+DATA.replace("11","100000")),log);
        noOutput();
        assertEquals(3,invoke(HEADER+DATA,"--max-work","1"),log);
        assertTrue(log.contains("Increase --max-work") && log.contains("No approximation"),log);
        noOutput();
    }

    @Test void underflowIsFlaggedAndExactFractionsAreAvailable() throws Exception {
        String t="t\t1\tx\t1000\nt\t2\ty\t1000\nt\t1\ty\t0\nt\t2\tx\t0\n";
        assertEquals(0,invoke(HEADER+t),log);
        assertTrue(log.contains("underflow"),log);
        assertTrue(rows("weights").get(1).startsWith("t\t2\t1\t"));
        assertTrue(Double.isFinite(Double.parseDouble(rows("fisher").get(1).split("\t")[5])));
    }
}
