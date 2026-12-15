/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Element;

class Lme4ConfidenceIntervalsTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private int run(String op, String target, String... options) throws IOException {
        Path input = dir.resolve("model.tsv");
        StringBuilder table = new StringBuilder("y\tcondition\tfamily\n");
        int[] deltas = {2,4,3,5,1};
        for (int g=0; g<deltas.length; g++) {
            table.append(7*g).append("\tA\t").append(g).append('\n');
            table.append(7*g + deltas[g]).append("\tB&x\t").append(g).append('\n');
        }
        table.append("NA\tB&x\t5\n");
        Files.writeString(input,table);
        var args = new ArrayList<>(List.of(op,"--input",input.toString(),"--out",dir.resolve(target).toString(),
                "--formula","y ~ condition + (1|family)","--family","gaussian"));
        Collections.addAll(args,options);
        return Lme4Cli.run(args.toArray(String[]::new),new PrintStream(messages),new PrintStream(messages));
    }
    @Test void fitIntervalsUseRetainedRowsAndSeparateDfForEachMethod() throws Exception {
        assertEquals(0,run("fit","residual","--interval-method","residual-t"),messages.toString());
        assertFalse(Files.exists(dir.resolve("residual/inference.tsv")));
        String[] r=Files.readAllLines(dir.resolve("residual/confidence-intervals.tsv")).get(2).split("\t");
        assertEquals("conditionB&x",r[0]);
        assertEquals(6,Double.parseDouble(r[3]),0);
        assertEquals(3-2.446911851*Math.sqrt(.5),Double.parseDouble(r[6]),1e-5);
        assertEquals(0,run("fit","satt","--interval-method","satterthwaite","--conf-level","0.90"),messages.toString());
        assertFalse(Files.exists(dir.resolve("satt/inference.tsv")));
        String[] s=Files.readAllLines(dir.resolve("satt/confidence-intervals.tsv")).get(2).split("\t");
        assertEquals(4,Double.parseDouble(s[3]),1e-4);
        assertEquals(3+2.131846786*Math.sqrt(.5),Double.parseDouble(s[7]),1e-5);
    }
    @Test void plotKeepsCallerOrderAndProducesParseableSvgWithEscapedTermNames() throws Exception {
        assertEquals(0,run("plot-model","figure","--terms","conditionB&x,(Intercept)"),messages.toString());
        var rows=Files.readAllLines(dir.resolve("figure/forest.tsv"));
        String[] first=rows.get(1).split("\t");
        assertEquals("conditionB&x",first[1]); assertEquals("3.00 *",first[8]);
        assertEquals(6,Double.parseDouble(first[5]),0); assertEquals(4,Double.parseDouble(first[6]),1e-4);
        var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("figure/forest.svg").toFile());
        var lines=doc.getElementsByTagName("line");
        assertEquals(2,lines.getLength());
        assertEquals("conditionB&x",((Element)lines.item(0).getParentNode()).getAttribute("data-term"));
        assertEquals("(Intercept)",((Element)lines.item(1).getParentNode()).getAttribute("data-term"));
    }
    @Test void rejectsUnusableLevelAndDuplicateOrMissingForestTerms() throws Exception {
        assertEquals(2,run("fit","invalid","--interval-method","residual-t","--conf-level","1"));
        assertEquals(2,run("fit","unspecified","--conf-level","0.05"));
        assertEquals(2,run("plot-model","duplicates","--terms","conditionB&x,conditionB&x"));
        assertEquals(2,run("plot-model","unknown","--terms","absent"));
        assertFalse(Files.exists(dir.resolve("unknown/forest.svg")));
    }
}
