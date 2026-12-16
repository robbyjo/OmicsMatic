/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class OncoScoreCliTest {
    @TempDir Path root;
    private final PrintStream log = new PrintStream(new ByteArrayOutputStream());
    private Path text(String file,String value) throws IOException {
        Path path = root.resolve(file); Files.writeString(path,value); return path;
    }
    private int score(String label,String counts,String... options) throws IOException {
        var args = new ArrayList<>(List.of("score-original","--counts",text(label+".tsv",counts).toString(),"--out",root.resolve(label).toString()));
        args.addAll(List.of(options)); return OncoScoreCli.run(args.toArray(String[]::new),log,log);
    }
    @Test void routesAndOptionsReturnUsefulDiagnostics() {
        var output = new ByteArrayOutputStream();
        var printer = new PrintStream(output);
        assertEquals(0,OncoScoreCli.run(new String[]{"--help"},printer,printer));
        for (String op : List.of("score-original","query-original","combine","novelty","query")) assertTrue(output.toString().contains(op));
        assertEquals(2,OncoScoreCli.run(new String[]{"bad"},log,log));
        assertEquals(2,OncoScoreCli.run(new String[]{"query-original","--unknown","x"},log,log));
    }
    @Test void genuineInputPrerequisitesSkipWithAction() throws Exception {
        assertEquals(3,score("missing-runtime",OncoScoreCounts.COLUMNS+"\nX\t3\t1\n","--rscript",root.resolve("absent").toString()));
        assertTrue(Files.readString(root.resolve("missing-runtime/WARNINGS.md")).contains("--rscript"));
        assertEquals(3,score("library",OncoScoreCounts.COLUMNS+"\nX\t3\t1\n","--r-library",root.resolve("absent").toString()));
        assertEquals(3,score("empty",OncoScoreCounts.COLUMNS+"\n"));
    }
    @Test void malformedCountsAndUnsupportedParamsFailBeforeR() throws Exception {
        assertEquals(2,score("bad-count",OncoScoreCounts.COLUMNS+"\nX\t3.5\t1\n"));
        assertEquals(2,score("duplicate",OncoScoreCounts.COLUMNS+"\nX\t1\t1\nX\t2\t2\n"));
        assertEquals(2,score("base",OncoScoreCounts.COLUMNS+"\nX\t3\t1\n","--log-base","3"));
        assertEquals(2,score("cut",OncoScoreCounts.COLUMNS+"\nX\t3\t1\n","--cutoff","Inf"));
        assertEquals(2,score("series","timepoint\t"+OncoScoreCounts.COLUMNS+"\nday\tX\t3\t1\n"));
    }
    @Test void validatesGenesAndUpstreamLimit() throws Exception {
        assertEquals(List.of("SETBP1","ASXL1"),List.copyOf(OncoScoreCli.genes(text("genes","SETBP1\nASXL1\nSETBP1\n"))));
        assertThrows(IOException.class,()->OncoScoreCli.genes(text("illegal","ASXL1&term=BAD\n")));
        StringBuilder list = new StringBuilder(); for(int i=0;i<=100;i++) list.append("G").append(i).append('\n');
        assertThrows(IOException.class,()->OncoScoreCli.genes(text("too-many",list.toString())));
    }
    @Test void resultMustHaveCorrectAxesAndEveryQueryRow() throws Exception {
        var ids = Set.of("X","Y"); String h = OncoScoreCounts.COLUMNS+"\n";
        assertEquals(2,OncoScoreCli.checkResult(text("rows",h+"X\t5\t3\nY\tNA\t-1\n"),false,ids));
        assertThrows(IOException.class,()->OncoScoreCli.checkResult(text("partial",h+"Y\t1\t1\n"),false,ids));
        assertThrows(IOException.class,()->OncoScoreCli.checkResult(text("twice",h+"Y\t1\t1\nY\t1\t1\n"),false,ids));
        assertEquals(0,OncoScoreCli.checkResult(text("none",OncoScoreCounts.COLUMNS+"\tPercCit\talpha\t1/alpha\tPercCit*1/alpha\tOncoScore\tClustering\n"),true,ids));
    }
}
