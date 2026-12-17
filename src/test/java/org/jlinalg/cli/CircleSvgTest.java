/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CircleSvgTest {
    @TempDir Path tmp;

    @Test void escapedNamesAndLargeArc() throws Exception {
        var file=Files.writeString(tmp.resolve("e"),"id\tsource\ttarget\tweight\nx<y\tA&B\tA&B\t8\nr\tC\tA&B\t1\n");
        ChordPlot.run("chord",file,tmp,Map.of(),new HashMap<>(),new ArrayList<>());
        var svg=tmp.resolve("plot.svg");
        var doc=javax.xml.parsers.DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(svg.toFile());
        assertTrue(doc.getDocumentElement().getTextContent().contains("x<y · A&B"));
        assertTrue(Files.readString(svg).contains("0 1 1 "));
    }
}
