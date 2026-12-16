/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PopLdDecayPlotTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private static final String SUMMARY = "#Dist Mean_r^2 Mean_D' Sum_r^2 Sum_D' NumberPairs\n";

    private int run(String name, String... opts) {
        List<String> args = new ArrayList<>(List.of(opts));
        args.addAll(List.of("--out",root.resolve(name).toString()));
        var log = new PrintStream(messages);
        return PopLdDecayPlot.run(args.toArray(String[]::new),log,log);
    }
    private Path input(String name, String data) throws Exception {
        Path p = root.resolve(name);
        Files.writeString(p,data);
        return p;
    }

    @Test void averagesPublishedSumsAcrossShardsAndKeepsUndefinedDprimeBins() throws Exception {
        input("a.stat",SUMMARY+"1 0.2 NA 0.4 NA 2\n9 0.8 0.5 2.4 1.5 3\n100 0.2 NA 0.4 NA 2\n");
        input("b.stat",SUMMARY+"10 0.5 0.75 1 1.5 2\n");
        Path list = input("list","a.stat\tWine\nb.stat\tWine\nb.stat\tTable1\n");
        assertEquals(0,run("out","--list",list.toString(),"--measure","both","--edition","3.26"),messages::toString);
        var rows = Files.readAllLines(root.resolve("out/curves.tsv"));
        assertTrue(rows.stream().anyMatch(r -> r.startsWith("Wine\tr2\t10\t") && Math.abs(Double.parseDouble(r.split("\t")[3])-.56)<1e-12));
        assertTrue(rows.contains("Wine\tdprime\t10\t0.5\t3"));
        assertTrue(rows.contains("Wine\tdprime\t200\tNaN\t0"));
        assertTrue(rows.contains("Table1\tr2\t20\t0.5\t2"));
        assertEquals(960,ImageIO.read(root.resolve("out/decay.png").toFile()).getWidth());
        assertEquals("%PDF",new String(Files.readAllBytes(root.resolve("out/decay.pdf")),0,4,java.nio.charset.StandardCharsets.US_ASCII));
    }

    @Test void quantilesUseTruncatedWeightAndSeparateOriginalBinCoordinates() throws Exception {
        Path p=input("hist","#Dist R^2 R^2_count\n#2SampleSize 42\n10 0.1 1\n10 0.4 1\n10 0.9 1\n11 0.3 5\n100 0.6 8\n");
        assertEquals(0,run("out","--input",p.toString(),"--method","MedianBin"),messages::toString);
        assertEquals(List.of("population\tmeasure\tdistance_bp\testimate\tpairs","Population\tr2\t0\t0.1\t3",
                "Population\tr2\t10\t0.3\t5","Population\tr2\t0\t0.6\t8"),Files.readAllLines(root.resolve("out/curves.tsv")));
    }

    @Test void hillWeirUsesTheOriginalRModelAndCountWeights() throws Exception {
        Path p=input("h","#Dist R^2 R^2_count\n#2SampleSize 48\n"
                +"10 0.79 5\n10 0.55 3\n20 0.56 7\n20 0.45 2\n50 0.38 7\n50 0.26 4\n100 0.19 8\n100 0.17 2\n"
                +"300 0.09 8\n300 0.06 4\n1000 0.04 7\n1000 0.02 4\n1600 0.035 8\n1600 0.021 3\n");
        assertEquals(0,run("out","--input",p.toString(),"--method","HW"),messages::toString);
        String[] fit=Files.readAllLines(root.resolve("out/models.tsv")).get(1).split("\t");
        assertEquals(.01921398206863565,Double.parseDouble(fit[2]),3e-8);
        assertEquals(1.018395735844891,Double.parseDouble(fit[6]),1e-9);
        assertEquals("48",fit[3]);
        Path groups = input("groups","h\tcohort A\t52\n");
        assertEquals(2,run("wrong-size","--list",groups.toString(),"--method","HW"));
        assertTrue(Files.readString(root.resolve("wrong-size/WARNINGS.md")).contains("Inconsistent #2SampleSize"));
    }

    @Test void importsPlinkPairValuesAndReportsExcludedPairs() throws Exception {
        Path p=input("plink.ld","CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n1 100 a 1 109 b .27\n1 109 b 1 100 c .49\n1 100 a 2 103 z .87\n1 100 a 1 108 d NA\n");
        assertEquals(0,run("out","--input",p.toString(),"--format","plink","--edition","3.26"),messages::toString);
        assertTrue(Files.readAllLines(root.resolve("out/curves.tsv")).contains("Population\tr2\t10\t0.38\t2"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("1 cross-chromosome pairs and 1 missing"));
    }

    @Test void incompatibleScientificInputsFailAndAbsentFileSkips() throws Exception {
        Path p=input("summary",SUMMARY+"10 0.22 NA 0.44 NA 2\n");
        assertEquals(2,run("wrong","--input",p.toString(),"--method","HW"));
        assertTrue(Files.readString(root.resolve("wrong/WARNINGS.md")).contains("six-column") ||
                   Files.readString(root.resolve("wrong/WARNINGS.md")).contains("Six-column"));
        assertFalse(Files.exists(root.resolve("wrong/curves.tsv")));
        assertEquals(2,run("historical","--input",p.toString(),"--edition","3.26","--method","HW"));
        assertEquals(3,run("skipped","--input",root.resolve("absent").toString()));
    }
}
