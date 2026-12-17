/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BorutaSummaryTest {
    @TempDir Path tmp;
    private void execute(String rows) throws Exception {
        Path p=tmp.resolve("input.tsv");
        Files.writeString(p,"group\tfeature\tplatform\tmedian\tdecision\n"+rows);
        BorutaSummary.accept(p,tmp,new ArrayList<>());
    }
    @Test void descendingWithinGroupsAndStableOnTies() throws Exception {
        execute("g\tq\tb\t-1\tConfirmed\nh\tx\ta\t4\tRejected\ng\tq\ta\t2\tRejected\ng\ty\ta\t2.0\tTentative\n");
        var ranks=Files.readAllLines(tmp.resolve("ranked.tsv"));
        assertEquals("g\t1\tq\ta\t2\tRejected",ranks.get(1));
        assertEquals("g\t1\ty\ta\t2.0\tTentative",ranks.get(2));
        assertEquals("g\t3\tq\tb\t-1\tConfirmed",ranks.get(3));
        assertEquals("h\t1\tx\ta\t4\tRejected",ranks.get(4));
        assertEquals("g\t3\t1\t1\t1",Files.readAllLines(tmp.resolve("summary.tsv")).get(1));
    }
    @Test void invalidOrDuplicateRowsFail() {
        String row="g\tx\ty\t0\tConfirmed\n";
        for (String s:List.of("",row+row,row.replace("0","NaN"),row.replace("0","0x1p2"),
                row.replace("Confirmed","Yes"),"g\tx\ty\t0\n"))
            assertThrows(IOException.class,()->execute(s));
    }
}
