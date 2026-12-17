/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OmeroReviewCliTest {
    @TempDir Path dir;
    private static final String HEADER = "channel\tz\tt\tpath\n";
    private static final String RED = "1|10:110$FF0000";

    private void image(String name, int type, int... values) throws Exception {
        var plane = new BufferedImage(values.length, 1, type);
        plane.getRaster().setSamples(0, 0, values.length, 1, 0, values);
        assertTrue(ImageIO.write(plane, name.endsWith(".png") ? "png" : "tiff", dir.resolve(name).toFile()));
    }

    private Path command(int code, String name, String rows, String channels, String... more) throws Exception {
        Path input = dir.resolve(name + ".tsv"), target = dir.resolve(name);
        if (rows != null) Files.writeString(input, HEADER + rows);
        var args = new java.util.ArrayList<>(java.util.List.of("render", "--input", input.toString(),
                "--channels", channels, "--out", target.toString()));
        args.addAll(java.util.List.of(more));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer)) {
            int result = OmeroReviewCli.run(args.toArray(String[]::new), log, log);
            assertEquals(code, result, buffer::toString);
        }
        assertTrue(Files.readString(target.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(target.resolve("channels.tsv")));
            assertFalse(Files.exists(target.resolve("channel-1.png")));
            assertFalse(Files.exists(target.resolve("composite.png")));
        }
        return target;
    }

    @Test void selectedZTAndRoiKeepRaw16BitValuesAndSaturateColorSums() throws Exception {
        image("a.png", BufferedImage.TYPE_USHORT_GRAY, 10, 60, 110, 65535);
        image("b.tif", BufferedImage.TYPE_USHORT_GRAY, 600, 300, 500, 100);
        var out = command(0, "ok", "1\t0\t0\tother.png\n2\t1\t3\tb.tif\n1\t1\t3\ta.png\n",
                RED + ",2|100:500$FF8040,-3|0:1$FFFFFF", "--z", "1", "--t", "3", "--region", "1,0,3,1");
        var merged = ImageIO.read(out.resolve("composite.png").toFile());
        assertEquals(3, merged.getWidth());
        assertEquals(0xff4020, merged.getRGB(0, 0) & 0xffffff);
        assertEquals(0xff8040, merged.getRGB(1, 0) & 0xffffff);
        assertEquals(0xff0000, merged.getRGB(2, 0) & 0xffffff);
        assertFalse(Files.exists(out.resolve("channel-3.png")));
        var lines = Files.readAllLines(out.resolve("channels.tsv"));
        assertEquals(3, lines.size());
        assertTrue(lines.get(1).contains("\t60\t65535\t"));
        assertTrue(lines.get(1).contains("\t0\t2\t"));
    }

    @Test void clippingWarnsWithoutChangingUnderlyingCounts() throws Exception {
        image("a.png", BufferedImage.TYPE_BYTE_GRAY, 0, 10, 1);
        Path out = command(0, "dark", "1\t0\t0\ta.png\n", RED);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("clipped"));
        assertTrue(Files.readString(out.resolve("channels.tsv")).contains("\t3\t0\t"));
    }

    @Test void missingPrerequisitesSkipIncludingAfterValidFirstChannel() throws Exception {
        image("a.png", BufferedImage.TYPE_BYTE_GRAY, 0, 60);
        command(3, "input", null, RED);
        command(3, "plane", "1\t0\t0\ta.png\n", RED, "--z", "2");
        command(3, "file", "1\t0\t0\ta.png\n2\t0\t0\tabsent.png\n", RED + ",2|0:100$0000FF");
    }

    @Test void invalidWindowsRegionsAndPlanesFailClosed() throws Exception {
        String rows = "1\t0\t0\ta.png\n";
        image("a.png", BufferedImage.TYPE_BYTE_GRAY, 0, 60);
        image("b.png", BufferedImage.TYPE_BYTE_GRAY, 0, 60, 1);
        image("rgb.png", BufferedImage.TYPE_INT_RGB, 1);
        command(2, "bad", rows, "1|8:8$FFFF00");
        command(2, "range", rows, "1|0:256$00000F");
        command(2, "invalid", rows, "1|0:1$fff");
        command(2, "disabled", rows, "-" + RED);
        command(2, "dup", rows, RED + "," + RED);
        command(2, "dupPlane", rows + rows, RED);
        command(2, "crop", rows, RED, "--region", "1,0,2,1");
        command(2, "shape", rows + "2\t0\t0\tb.png\n", RED + ",2|0:100$FF00FF", "--region", "1,0,1,1");
        command(2, "color", "1\t0\t0\trgb.png\n", RED);
    }
}
