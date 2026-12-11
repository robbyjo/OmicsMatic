/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CytomapperCliTest {
    @TempDir Path dir;

    private Path tiff(String name, int... pixels) throws IOException {
        BufferedImage image=new BufferedImage(pixels.length,1,BufferedImage.TYPE_USHORT_GRAY);
        image.getRaster().setSamples(0,0,pixels.length,1,0,pixels);
        Path file=dir.resolve(name);
        assertTrue(ImageIO.write(image,"tiff",file.toFile()));
        return file;
    }
    private Path text(String name, String value) throws IOException { return Files.writeString(dir.resolve(name),value); }
    private int run(String op, String destination, String... options) {
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(destination).toString()));
        args.addAll(List.of(options));
        return CytomapperCli.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void markerMediansRespectMaskIdentityAndPreserveUnmatchedLabels() throws Exception {
        Path mask=tiff("mask.tif",0,3,3,3,27,27);
        tiff("cd8.tif",65000,7,1,4,2,8);
        tiff("cd68.tif",200,0,1,2,6,6);
        Path channels=text("channels.tsv","marker\timage\tpage\nCD8\tcd8.tif\t1\nCD68\tcd68.tif\t1\n");
        Path labels=text("cells.tsv","cell_id\tphenotype\n3\tCD8 T\n99\tother\n");
        Path gates=text("gates.tsv","phenotype\tmarker\tmin_inclusive\tmax_exclusive\nreview\tCD8\t4\tNA\nreview\tCD68\tNA\t6\n");
        assertEquals(0,run("marker-review","out","--mask",mask.toString(),"--channels",channels.toString(),"--labels",labels.toString(),"--gates",gates.toString()));
        assertEquals(List.of("cell_id\tphenotype\tmarker\tpixels\tmean\tmedian","3\tCD8 T\tCD8\t3\t4.0\t4.0","27\tNA\tCD8\t2\t5.0\t5.0",
                             "3\tCD8 T\tCD68\t3\t1.0\t1.0","27\tNA\tCD68\t2\t6.0\t6.0"),Files.readAllLines(dir.resolve("out/markers.tsv")));
        assertEquals(List.of("cell_id\tphenotype\tmask_pixels\tstatus","3\tCD8 T\t3\tmatched","27\tNA\t2\tmask_only","99\tother\t0\tannotation_only"),
                     Files.readAllLines(dir.resolve("out/mask-labels.tsv")));
        assertEquals(List.of("cell_id\tphenotype\tgate\tin_gate","3\tCD8 T\treview\ttrue","27\tNA\treview\tfalse"),Files.readAllLines(dir.resolve("out/gates.tsv")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("1 mask cells"));
    }
    @Test void aFailedLaterChannelPublishesNoPartialMeasurements() throws Exception {
        Path mask=tiff("mask.tif",0,1,1);
        tiff("first.tif",0,4,4); tiff("other-size.tif",3,3);
        Path channels=text("c.tsv","marker\timage\tpage\nA\tfirst.tif\t1\nB\tother-size.tif\t1\n");
        assertEquals(2,run("marker-review","bad","--mask",mask.toString(),"--channels",channels.toString()));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("Unregistered dimensions"));
        assertFalse(Files.exists(dir.resolve("bad/markers.tsv")));
        assertFalse(Files.exists(dir.resolve("bad/mask-labels.tsv")));
    }
    @Test void unavailableRReturnsActionableSkip() throws Exception {
        Path images=text("images.rds","runtime discovery probe");
        assertEquals(3,run("plot-pixels","skip","--images",images.toString(),"--roi","one","--channels","CD8","--rscript",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(dir.resolve("skip/image.png")));
    }
    @Test void reversedBrushBoundsFailBeforeRuntime() throws Exception {
        Path cells=text("cells.rds","invalid bound probe");
        assertEquals(2,run("brush-gate","bad-bound","--cells",cells.toString(),"--cells-key","roi","--roi","X","--assay","exprs",
                "--x-marker","CD8","--y-marker","CD68","--xmin","5","--xmax","2","--ymin","0","--ymax","4"));
        assertTrue(Files.readString(dir.resolve("bad-bound/WARNINGS.md")).contains("xmin is greater than xmax"));
        assertFalse(Files.exists(dir.resolve("bad-bound/selected.tsv")));
    }

}
