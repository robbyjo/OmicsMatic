/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TracerPlotTest {
    @TempDir Path directory;

    private int plot(String... args) {
        var output = new PrintStream(new ByteArrayOutputStream());
        return TracerPlot.run(args, output, output);
    }

    @Test void rendersAllRetainedDrawsAndNormalizedContinuousDensity() throws Exception {
        Path log = directory.resolve("states.log"), dest = directory.resolve("rendered");
        Files.writeString(log,"state\ttheta\n0\t-2.0\n10\t-1.0\n20\t0.0\n30\t1.0\n40\t2.0\n50\t4.0\n");
        assertEquals(0,plot("--log",log.toString(),"--parameter","theta","--burnin-states","10","--out",dest.toString()));
        var rows = Files.readAllLines(dest.resolve("trace.tsv"));
        assertEquals(6,rows.size());
        assertEquals("1\t10\t-1.0",rows.get(1));
        assertEquals("1\t50\t4.0",rows.get(5));
        var density = Files.readAllLines(dest.resolve("marginal.tsv"));
        assertEquals(513,density.size());
        double area = 0, oldX = 0, oldY = 0;
        for (int i=1;i<density.size();i++) {
            String[] fields=density.get(i).split("\t");
            double x=Double.parseDouble(fields[1]), y=Double.parseDouble(fields[2]);
            assertTrue(y>=0);
            if (i>1) area += (x-oldX)*(y+oldY)/2;
            oldX=x; oldY=y;
        }
        // The original uses 512 data bins and 1,024 kernel bins with different spacing.
        assertEquals(1.0,area,0.002);
        assertEquals(1200,ImageIO.read(dest.resolve("trace.png").toFile()).getWidth());
        assertEquals(520,ImageIO.read(dest.resolve("marginal.png").toFile()).getHeight());
        assertEquals(2,plot("--log",log.toString(),"--parameter","theta","--out",dest.toString()));
    }

    @Test void alignsNominalLabelsAcrossIndependentChains() throws Exception {
        Path first=directory.resolve("a.log"), second=directory.resolve("b.log"), manifest=directory.resolve("logs.txt");
        Files.writeString(first,"state\tregime\n0\tlow\n1\thigh\n2\thigh\n3\tlow\n");
        Files.writeString(second,"state\tregime\n0\thigh\n1\tlow\n2\thigh\n3\thigh\n");
        Files.writeString(manifest,"a.log\nb.log\n");
        Path dest=directory.resolve("levels");
        assertEquals(0,plot("--logs",manifest.toString(),"--parameter","regime","--out",dest.toString()));
        String text=Files.readString(dest.resolve("marginal.tsv"));
        assertTrue(text.contains("1\tlow\t0.5\tempirical_probability"));
        assertTrue(text.contains("2\thigh\t0.75\tempirical_probability"));
        assertTrue(Files.readString(dest.resolve("trace.tsv")).contains("2\t0\thigh"));
    }

    @Test void preservesConstantTraceAndExplainsUndefinedDensity() throws Exception {
        Path log=directory.resolve("fixed.log"),dest=directory.resolve("fixed");
        Files.writeString(log,"state\tfixed\n0\t2.0\n10\t2.0\n20\t2.0\n");
        assertEquals(0,plot("--log",log.toString(),"--parameter","fixed","--out",dest.toString()));
        assertTrue(Files.isRegularFile(dest.resolve("trace.png")));
        assertFalse(Files.exists(dest.resolve("marginal.png")));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("bandwidth"));
    }
}
