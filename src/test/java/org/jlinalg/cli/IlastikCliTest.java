/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IlastikCliTest {
    @TempDir Path root;

    private Path mask(String name, int... labels) throws Exception {
        var image = new BufferedImage(labels.length,1,BufferedImage.TYPE_BYTE_GRAY);
        image.getRaster().setSamples(0,0,labels.length,1,0,labels);
        Path file=root.resolve(name+".png");
        assertTrue(ImageIO.write(image,"PNG",file.toFile()));
        return file;
    }

    private int invoke(String... args) throws Exception {
        try (var out=new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return IlastikCli.run(args,out,out);
        }
    }

    @Test void usesConditioningMaskAndSelectedLabels() throws Exception {
        Path a=mask("a",255,255,255,255,0), b=mask("b",2,2,2,0,0), dest=root.resolve("result");
        assertEquals(0,invoke("--method","colocalization","--given-mask",a.toString(),"--given-value","255",
                "--target-mask",b.toString(),"--target-value","2","--out",dest.toString()));
        assertEquals("5\t4\t3\t3\t0.75",Files.readAllLines(dest.resolve("colocalization.tsv")).get(1));
    }

    @Test void emptyDenominatorHasNoProbabilityAndBadGridProducesNoCounts() throws Exception {
        Path a=mask("a",0,0), b=mask("b",1,1), dest=root.resolve("empty");
        assertEquals(0,invoke("--method","colocalization","--given-mask",a.toString(),"--target-mask",b.toString(),"--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("colocalization.tsv")).endsWith("0\t2\t0\tNA\n"));
        assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
        Path bad=root.resolve("different");
        assertEquals(2,invoke("--method","colocalization","--given-mask",a.toString(),"--target-mask",mask("c",1).toString(),"--out",bad.toString()));
        assertFalse(Files.exists(bad.resolve("colocalization.tsv")));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("grid"));
    }

    @Test void missingRuntimeSkipsAndNamesRecovery() throws Exception {
        Path dest=root.resolve("skipped");
        assertEquals(3,invoke("--method","predict","--home",root.resolve("absent").toString(),"--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("install.py"));
        assertFalse(Files.exists(dest.resolve("results")));
    }
}
