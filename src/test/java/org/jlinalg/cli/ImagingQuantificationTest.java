/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ImagingQuantificationTest {
    @TempDir Path root;
    private String file(String name, String s) throws IOException {
        return Files.writeString(root.resolve(name),s).toString();
    }
    private int run(String tool,String op,String folder,String... args) {
        var a = new ArrayList<>(List.of(tool,op,"--out",root.resolve(folder).toString()));
        a.addAll(List.of(args));
        return JLinAlgCli.run(a.toArray(String[]::new),System.out,System.err);
    }
    private List<String> rows(String name) throws IOException { return Files.readAllLines(root.resolve(name)); }

    @Test void polygonSignScaleAndClosure() throws Exception {
        String input = file("r.tsv","region\tPoints\na\t1,1 4,1 4,3 1,3\nb\t1,3 4,3 4,1 1,1 1,3\nc\t0,0 2,2 0,2 2,0\n");
        assertEquals(0,run("pracma","polyarea","areas","--regions",input,"--um-per-pixel","0.5"));
        var v = rows("areas/regions.tsv");
        assertTrue(v.get(1).endsWith("\t1.5\t1.5"));
        assertTrue(v.get(2).endsWith("\t-1.5\t1.5"));
        assertTrue(v.get(3).endsWith("\t0.0\t0.0"));
        assertTrue(Files.readString(root.resolve("areas/WARNINGS.md")).contains("zero-area"));
        assertEquals(2,run("pracma","polyarea","bad","--regions",input,"--um-per-pixel","-1"));
        assertThrows(IOException.class,() -> PracmaCli.area("1,2 2,3 NaN,4",1));
    }

    private void mask(String file,int... pixels) throws IOException {
        var img = new BufferedImage(pixels.length,1,BufferedImage.TYPE_USHORT_GRAY);
        img.getRaster().setSamples(0,0,pixels.length,1,0,pixels);
        assertTrue(ImageIO.write(img,"PNG",root.resolve(file).toFile()));
    }
    private int track(String s,String dir,String threshold,String... extra) {
        var a = new ArrayList<>(List.of("--sessions",s,"--transform","registered","--threshold",threshold));
        a.addAll(List.of(extra));
        return run("roimatchpub","match",dir,a.toArray(String[]::new));
    }

    @Test void modeIncludesBackgroundAndReviewIsExplicit() throws Exception {
        mask("a.png",5,5,5,5,7,7,7,7,9,9,0,0);
        mask("b.png",300,300,300,0,0,0,11,11,0,10,10,0);
        String s = file("s.tsv","session\tmask\npre\ta.png\npost\tb.png\n");
        assertEquals(0,track(s,"auto",".5"));
        // ROI 7 ties with background in the forward pass. The reverse pass recovers it.
        assertEquals(List.of("roi_pre\troi_post\tdecision","5\t300\tpending","7\t11\tpending"),
                rows("auto/candidates.tsv"));
        assertFalse(Files.exists(root.resolve("auto/accepted.tsv")));
        String review = file("review.tsv","roi_pre\troi_post\tdecision\n5\t300\taccept\n7\t11\treject\n");
        assertEquals(0,track(s,"final",".5","--decisions",review));
        assertEquals(2, rows("final/accepted.tsv").size());
        assertEquals(2,track(s,"moved",".75","--decisions",review));
        assertFalse(Files.exists(root.resolve("moved/accepted.tsv")));
        assertEquals(3,track(s,"missing",".5","--decisions",root.resolve("gone").toString()));
    }
    @Test void completeTuplesRequireAnAvailableLabelInEverySession() throws Exception {
        mask("a.png",1,1,2,2,3);
        mask("b.png",5,5,5,5,6);
        mask("c.png",9,9,8,8,0);
        String s = file("s.tsv","session\tmask\nA\ta.png\nB\tb.png\nC\tc.png\n");
        assertEquals(0,track(s,"auto",".5"));
        assertEquals(List.of("roi_A\troi_B\troi_C\tdecision","1\t5\t9\tpending"),rows("auto/candidates.tsv"));
    }

    @Test void movingToFixedWithNearestResamplingAndRankCheck() throws Exception {
        mask("fixed.png",0,1,1,0);
        mask("moving.png",8,8,0,0);
        var sessions = file("s.tsv","session\tmask\npre\tfixed.png\npost\tmoving.png\n");
        String h = "session\tmoving_x\tmoving_y\tfixed_x\tfixed_y\n";
        String controls = file("c.tsv",h+"post\t1\t1\t2\t1\npost\t3\t1\t4\t1\npost\t2\t2\t3\t2\npost\t4\t2\t5\t2\n");
        for (String mode : List.of("affine","projective")) {
            assertEquals(0,run("roimatchpub","match",mode,"--sessions",sessions,"--controls",controls,
                    "--transform",mode,"--threshold","1"));
            assertEquals("1\t8\tpending",rows(mode+"/candidates.tsv").get(1));
            assertTrue(Double.parseDouble(rows(mode+"/transforms.tsv").get(2).split("\t")[2]) < 1e-10);
        }
        file("c.tsv",h+"post\t1\t1\t2\t2\npost\t2\t2\t3\t3\npost\t3\t3\t4\t4\n");
        assertEquals(2,run("roimatchpub","match","bad","--sessions",sessions,"--controls",controls,
                "--transform","affine","--threshold","0.5"));
    }

    @Test void distinctTargetsOnlyAndNoCrossFieldAssignments() throws Exception {
        String spots = file("spots.tsv","image\ttime\tgroup\tid\tx\ty\tz\n"
                +"A\t0\tSyp\ts1\t0\t0\t0\nA\t0\tSyp\ts2\t2\t0\t0\n"
                +"A\t0\tHOMER1\th1\t1\t0\t0\nA\t0\tHOMER1\th2\t0\t0\t0\n"
                +"A\t0\tHOMER1\th3\t2\t0\t1.001\nB\t0\tHOMER1\th1\t0\t0\t0\n"
                +"C\t0\tHOMER1\th1\t0\t0\t0\nC\t0\tSyp\ts1\t0\t0\t0\n");
        String fields = file("fields.tsv","image\ttime\tplate\twell\tarea_um2\tkeep\n"
                +"A\t0\tp\tw\t6\ttrue\nB\t0\tp\tw\t4\ttrue\nC\t0\tp\tw\t2\tfalse\n");
        for (String d : List.of("2","3")) {
            assertEquals(0,run("matlab-synapses","density",d,"--spots",spots,"--fields",fields,"--dimensions",d));
            assertEquals("p\tw\t2\t10.0\t4\t2\t"+(d.equals("2")?"2\t0.2":"1\t0.1"),rows(d+"/wells.tsv").get(1));
            var a = rows(d+"/assignments.tsv");
            assertEquals("A\t0\th1\ts1\t1.0\ttrue",a.get(1));
            assertEquals(5,a.size());
            assertTrue(a.get(4).endsWith("NA\tfalse"));
        }
        assertEquals(2,run("matlab-synapses","density","bad","--spots",spots,"--fields",
                file("bad.tsv",Files.readString(Path.of(fields)).replace("6\ttrue","0\ttrue")),"--dimensions","3"));
    }
}
