package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MajiqCatCliTest {
    @TempDir Path dir;

    @Test void matchesBothEventIdentifiersAndCountsEachGeneOnce() throws Exception {
        Path genes=dir.resolve("genes"),cats=dir.resolve("cats"),s4=dir.resolve("s4"),s5=dir.resolve("s5");
        Files.writeString(genes,"G1\nG2\nG3\n");
        Files.writeString(cats,"A\nB\n");
        String h="tissue\tgene_name\tlsv_id\tjunction_id\t";
        Files.writeString(s4,h+"psi_min\nBrain\tG1\tL1\tJ1\t1\nBrain\tG1\tL2\tJ2\t1\nBrain\tG2\tL3\tJ3\t1\n");
        Files.writeString(s5,h+"psi_max\nA\tG1\tL1\tJ1\t0\nA\tG1\tL1\tJ1\t0\nB\tG1\tL2\tJ2\t0\nB\tG2\tL4\tJ3\t0\n");
        Path dest=dir.resolve("out");
        assertEquals(0,MajiqCatCli.run(new String[]{"--consistent",s4.toString(),"--inadequate",s5.toString(),
                "--genes",genes.toString(),"--cats",cats.toString(),"--out",dest.toString()},System.out,System.err));
        assertEquals("Brain\t2\t1\t50.0\t1\t50.0",Files.readAllLines(dest.resolve("tissue-summary.tsv")).get(1));
        assertEquals(java.util.List.of("G3"),Files.readAllLines(dest.resolve("genes-without-consistent-events.txt")));
        assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
    }
}
