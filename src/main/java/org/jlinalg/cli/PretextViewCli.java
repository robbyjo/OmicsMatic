/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import javax.imageio.ImageIO;
import javax.imageio.stream.MemoryCacheImageOutputStream;

import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Static, single-level display of supplied symmetric observations for P164. */
final class PretextViewCli {
    private PretextViewCli() {}

    private static final String HELP = """
            pretext-view render --input levels.tsv[.gz] --out NEW
              [--palette inferno|black-body|kindlmann] [--min 0 --mid 0.5 --max 1]
              Tab-separated square matrix with header bin, then unique axis labels.
              Use matching row IDs and symmetric integer display levels from 0 to 255.
              Supply already binned levels. No scaling, raw data loading or curation.
              Static 0.2.5 color calculation. See docs/literature/pretext-view.md.
              SKIP3 missing input. FAIL2 invalid matrix, controls or output.
              pretext-view --license shows the upstream palette notice.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (Arrays.equals(args, new String[]{"--license"})) {
            out.print(NOTICE);
            return 0;
        }
        try {
            check(args[0].equals("render"), "Choose render");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "palette", "min", "mid", "max"));
            return VariantScoreAnalysis.execute("pretext-view", "render", options, out, err, (dir, manifest, warnings) -> {
                var pin = input(options, "input");
                String name = options.getOrDefault("palette", "inferno");
                int[] palette = switch (name) {
                    case "inferno" -> INFERNO;
                    case "black-body" -> BLACK_BODY;
                    case "kindlmann" -> KINDLMANN;
                    default -> throw new IllegalArgumentException("Choose inferno, black-body or kindlmann");
                };
                double lo = FollowupSupport.number(options, "min", 0);
                double mid = FollowupSupport.number(options, "mid", 0.5);
                double hi = FollowupSupport.number(options, "max", 1);
                check(0 <= lo && lo <= mid && mid <= hi && hi <= 1, "Require 0 <= min <= mid <= max <= 1");
                Curve curve = new Curve((float) lo, (float) mid, (float) hi);
                manifest.put("input_sha256", pin.sha256());
                manifest.put("study", "P164");
                manifest.put("display_version", "0.2.5");
                manifest.put("palette", name);
                manifest.put("gamma_min", curve.lo());
                manifest.put("gamma_mid", curve.mid());
                manifest.put("gamma_max", curve.hi());

                Matrix matrix = read(pin.path());
                int n = matrix.ids.length;
                manifest.put("bins", n);
                int[] colors = new int[256];
                Set<Integer> visible = new HashSet<>();
                try (var transfer = output(dir, "transfer.tsv", "level", "cells", "index", "rgb")) {
                    for (int level = 0; level < 256; level++) {
                        int index = curve.index(level);
                        colors[level] = palette[index];
                        if (matrix.counts[level] > 0) visible.add(colors[level]);
                        transfer.printRecord(level, matrix.counts[level], index, hex(colors[level]));
                    }
                }
                if (visible.size() == 1) {
                    warnings.add("WARNING. All cells have the same display color. Check the supplied levels and gamma controls.");
                }
                if (curve.lo() == curve.hi() && visible.size() > 1) {
                    warnings.add("WARNING. Flat gamma controls show contrast from binary32 rounding. Use distinct controls before interpreting differences.");
                }
                manifest.put("distinct_colors", visible.size());
                var image = new BufferedImage(n, n, BufferedImage.TYPE_INT_RGB);
                try (var axes = output(dir, "axes.tsv", "pixel", "bin")) {
                    for (int y = 0; y < n; y++) {
                        axes.printRecord(y, matrix.ids[y]);
                        for (int x = 0; x < n; x++) image.setRGB(x, y, colors[matrix.levels[y][x] & 255]);
                    }
                }
                byte[] png = encode(image);
                Files.write(dir.resolve("matrix.png"), png);
                writePlot(dir.resolve("view.svg"), matrix.ids, png, name, curve, colors);
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pretext-view --help.");
            return 2;
        }
    }

    // PretextView.cpp 0.2.5 lines 157–163 and 256–258, after texture sampling.
    // Use binary32 intermediates and choose the upper index for exact half ties.
    private record Curve(float lo, float mid, float hi) {
        int index(int level) {
            float t = level / 255f;
            float u = 1f - t;
            float value = u * u * lo + 2f * t * u * mid + t * t * hi;
            return Math.round(255f * value);
        }
    }

    private static void check(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private record Matrix(String[] ids, byte[][] levels, int[] counts) {}
    private static final Pattern LABEL = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.-]{0,23}");

    private static Matrix read(Path file) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            String first = in.readLine();
            check(first != null, "Empty matrix");
            String[] header = first.split("\t", -1);
            int n = header.length - 1;
            check(header[0].equals("bin") && n >= 1 && n <= 4096, "Start header with bin and supply 1 to 4096 labels");
            String[] ids = Arrays.copyOfRange(header, 1, n + 1);
            Set<String> seen = new HashSet<>();
            for (String id : ids) {
                check(LABEL.matcher(id).matches() && !id.equals("NA") && !id.equals("bin") && seen.add(id),
                        "Use unique 1–24 character axis IDs excluding bin and NA");
            }
            byte[][] levels = new byte[n][n];
            int[] counts = new int[256];
            for (int i = 0; i < n; i++) {
                String line = in.readLine();
                check(line != null, "Missing row " + ids[i]);
                String[] fields = line.split("\t", -1);
                check(fields.length == n + 1 && ids[i].equals(fields[0]), "Expected complete row for " + ids[i]);
                for (int j = 0; j < n; j++) {
                    String field = fields[j + 1];
                    int value = 0;
                    if (field.isEmpty() || field.length() > 3) throw invalid(ids[i], ids[j]);
                    for (int k = 0; k < field.length(); k++) {
                        int digit = field.charAt(k) - '0';
                        if (digit < 0 || digit > 9) throw invalid(ids[i], ids[j]);
                        value = 10 * value + digit;
                    }
                    if (value > 255) throw invalid(ids[i], ids[j]);
                    if (j < i && value != (levels[j][i] & 255)) {
                        throw new IOException("Asymmetric levels at " + ids[i] + " and " + ids[j]);
                    }
                    levels[i][j] = (byte) value;
                    counts[value]++;
                }
            }
            check(in.readLine() == null, "Unexpected extra matrix rows");
            return new Matrix(ids, levels, counts);
        }
    }

    private static IOException invalid(String row, String col) {
        return new IOException("Use an integer display level from 0 to 255 at " + row + ", " + col);
    }

    private static byte[] encode(BufferedImage image) throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new MemoryCacheImageOutputStream(bytes)) {
            if (!ImageIO.write(image, "png", stream)) throw new IOException("PNG writer unavailable");
        }
        return bytes.toByteArray();
    }

    private static String hex(int rgb) {
        return String.format(Locale.ROOT, "#%06X", rgb);
    }

    private static void writePlot(Path file, String[] ids, byte[] png, String palette, Curve curve, int[] colors)
            throws IOException {
        try (var svg = Files.newBufferedWriter(file)) {
            svg.write("""
                    <svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 1040 1120" width="1040" height="1120">
                    <title>Contact matrix</title>
                    <desc>Supplied levels in input order. The first bin is at the upper left.</desc>
                    <rect width="1040" height="1120" fill="white"/>
                    <g font-family="sans-serif" fill="#172739">
                    <text x="196" y="40" font-size="26" font-weight="bold">Contact matrix</text>
                    """);
            svg.write("<text x=\"196\" y=\"65\" font-size=\"15\">" + ids.length + " bins  /  " + palette
                    + "  /  Gamma controls " + curve.lo + ", " + curve.mid + ", " + curve.hi + "</text>\n");
            svg.write("<image x=\"196\" y=\"256\" width=\"768\" height=\"768\" style=\"image-rendering:pixelated\" xlink:href=\"data:image/png;base64,");
            svg.write(Base64.getEncoder().encodeToString(png));
            svg.write("\"/>\n<g font-family=\"monospace\" font-size=\"11\">\n");
            int ticks = Math.min(32, ids.length);
            for (int k = 0; k < ticks; k++) {
                int i = ticks == 1 ? 0 : Math.round(k * (ids.length - 1f) / (ticks - 1));
                double pos = 768 * (i + 0.5) / ids.length;
                svg.write("<text x=\"185\" y=\"" + (260 + pos) + "\" text-anchor=\"end\">" + ids[i] + "</text>\n");
                svg.write("<text transform=\"translate(" + (200 + pos) + " 246) rotate(-90)\">" + ids[i] + "</text>\n");
            }
            svg.write("</g>\n<text x=\"196\" y=\"1056\" font-size=\"14\">Supplied display level</text>\n");
            for (int i = 0; i < 256; i++) {
                svg.write("<rect x=\"" + (196 + 3 * i) + "\" y=\"1066\" width=\"3\" height=\"12\" fill=\"" + hex(colors[i]) + "\"/>\n");
            }
            for (int level : new int[]{0, 64, 128, 192, 255}) {
                svg.write("<text x=\"" + (197.5 + level * 3) + "\" y=\"1098\" text-anchor=\"middle\" font-size=\"13\">" + level + "</text>\n");
            }
            svg.write("</g>\n</svg>\n");
        }
    }

    // 8-bit RGB derived from the first three tables of ColorMapData.cpp at 1323a54.
    // Carry the table license in the JAR as well as in the source.
    private static final String NOTICE = """
            Copyright (c) 2021 Ed Harry, Wellcome Sanger Institute

            Permission is hereby granted, free of charge, to any person obtaining a copy
            of this software and associated documentation files (the "Software"), to deal
            in the Software without restriction, including without limitation the rights
            to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
            copies of the Software, and to permit persons to whom the Software is
            furnished to do so, subject to the following conditions:

            The above copyright notice and this permission notice shall be included in all
            copies or substantial portions of the Software.

            THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
            IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
            FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
            AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
            LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
            OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
            SOFTWARE.
            """;

    private static final int[] INFERNO = {
        0x010004, 0x010005, 0x010006, 0x020108, 0x02010a, 0x03010c, 0x04020e, 0x040210,
        0x050312, 0x060315, 0x070317, 0x080419, 0x0a041b, 0x0b051d, 0x0c0520, 0x0e0622,
        0x0f0624, 0x110726, 0x120729, 0x13082b, 0x15082d, 0x160830, 0x180932, 0x190935,
        0x1b0937, 0x1c093a, 0x1e093c, 0x20093e, 0x210941, 0x230943, 0x250946, 0x270948,
        0x28094a, 0x2a084d, 0x2c084f, 0x2e0751, 0x2f0753, 0x310655, 0x330657, 0x350559,
        0x37055b, 0x38045d, 0x3a045e, 0x3c0360, 0x3d0361, 0x3f0362, 0x410263, 0x420264,
        0x440266, 0x460266, 0x470267, 0x490268, 0x4a0269, 0x4c036a, 0x4d036a, 0x4f036b,
        0x50036b, 0x52046c, 0x53046c, 0x55056d, 0x56066d, 0x58066d, 0x59076e, 0x5b076e,
        0x5c086e, 0x5e096e, 0x5f0a6e, 0x610b6f, 0x620b6f, 0x630c6f, 0x650d6f, 0x660e6f,
        0x680f6f, 0x690f6f, 0x6b106f, 0x6c116f, 0x6e126f, 0x6f126f, 0x70136f, 0x72146f,
        0x73146f, 0x75156e, 0x76166e, 0x78176e, 0x79176e, 0x7b186e, 0x7c196e, 0x7e196d,
        0x7f1a6d, 0x811b6d, 0x821b6c, 0x831c6c, 0x851d6c, 0x861d6c, 0x881e6b, 0x891e6b,
        0x8b1f6a, 0x8c206a, 0x8e206a, 0x8f2169, 0x912269, 0x922268, 0x942368, 0x952467,
        0x972467, 0x982566, 0x9a2666, 0x9b2665, 0x9d2764, 0x9e2864, 0xa02863, 0xa12962,
        0xa22a62, 0xa42a61, 0xa52b60, 0xa72c60, 0xa82c5f, 0xaa2d5e, 0xab2e5d, 0xad2f5d,
        0xae2f5c, 0xb0305b, 0xb1315a, 0xb23259, 0xb43358, 0xb53358, 0xb73457, 0xb83556,
        0xb93655, 0xbb3754, 0xbc3853, 0xbd3952, 0xbf3951, 0xc03a50, 0xc23b4f, 0xc33c4e,
        0xc43d4d, 0xc53e4c, 0xc73f4b, 0xc8404a, 0xc94149, 0xcb4248, 0xcc4347, 0xcd4546,
        0xce4645, 0xcf4743, 0xd14842, 0xd24941, 0xd34a40, 0xd44c3f, 0xd54d3e, 0xd64e3d,
        0xd74f3b, 0xd9513a, 0xda5239, 0xdb5338, 0xdc5537, 0xdd5636, 0xde5734, 0xdf5933,
        0xe05a32, 0xe05c31, 0xe15d30, 0xe25f2e, 0xe3602d, 0xe4622c, 0xe5632b, 0xe66529,
        0xe66628, 0xe76827, 0xe86925, 0xe96b24, 0xe96c23, 0xea6e22, 0xeb7020, 0xeb711f,
        0xec731d, 0xed751c, 0xed761b, 0xee7819, 0xee7a18, 0xef7c16, 0xef7d15, 0xf07f13,
        0xf08112, 0xf18210, 0xf1840f, 0xf1860d, 0xf2880c, 0xf28a0a, 0xf28b08, 0xf38d07,
        0xf38f06, 0xf39104, 0xf49303, 0xf49503, 0xf49602, 0xf49801, 0xf49a01, 0xf49c01,
        0xf49e01, 0xf5a001, 0xf5a202, 0xf5a402, 0xf5a603, 0xf5a805, 0xf5a906, 0xf4ab08,
        0xf4ad0a, 0xf4af0c, 0xf4b10e, 0xf4b311, 0xf4b513, 0xf4b715, 0xf3b918, 0xf3bb1a,
        0xf3bd1c, 0xf3bf1f, 0xf2c121, 0xf2c324, 0xf2c526, 0xf1c729, 0xf1c92c, 0xf0cb2e,
        0xf0cd31, 0xf0cf34, 0xefd137, 0xefd33a, 0xeed53d, 0xeed740, 0xedd943, 0xeddb46,
        0xecdc49, 0xebde4d, 0xebe050, 0xeae254, 0xeae457, 0xeae65b, 0xe9e85f, 0xe9ea63,
        0xe9eb67, 0xe8ed6b, 0xe8ef6f, 0xe8f073, 0xe9f277, 0xe9f37c, 0xeaf580, 0xeaf684,
        0xebf888, 0xecf98c, 0xedfa90, 0xeefb94, 0xf0fc98, 0xf1fe9c, 0xf3ffa0, 0xf5ffa3
    };

    private static final int[] BLACK_BODY = {
        0x000000, 0x030101, 0x060201, 0x0a0302, 0x0d0402, 0x0f0503, 0x110603, 0x140704,
        0x150804, 0x170905, 0x190a05, 0x1a0b06, 0x1c0b06, 0x1d0c07, 0x1f0d08, 0x200e08,
        0x210f09, 0x230f09, 0x24100a, 0x25100a, 0x27110b, 0x28110b, 0x2a120c, 0x2b120c,
        0x2d120d, 0x2e130d, 0x30130e, 0x31130e, 0x33140f, 0x35140f, 0x36140f, 0x381510,
        0x391510, 0x3b1511, 0x3c1611, 0x3e1611, 0x401612, 0x411712, 0x431712, 0x441713,
        0x461813, 0x481813, 0x491813, 0x4b1814, 0x4c1914, 0x4e1914, 0x501915, 0x511a15,
        0x531a15, 0x551a15, 0x561a16, 0x581b16, 0x5a1b16, 0x5b1b16, 0x5d1b17, 0x5f1c17,
        0x601c17, 0x621c18, 0x641c18, 0x661c18, 0x671d18, 0x691d19, 0x6b1d19, 0x6d1d19,
        0x6e1d19, 0x701e1a, 0x721e1a, 0x731e1a, 0x751e1a, 0x771e1b, 0x791e1b, 0x7a1f1b,
        0x7c1f1c, 0x7e1f1c, 0x801f1c, 0x821f1c, 0x831f1d, 0x85201d, 0x87201d, 0x89201d,
        0x8b201e, 0x8c201e, 0x8e201e, 0x90201e, 0x92201f, 0x94201f, 0x95211f, 0x972120,
        0x992120, 0x9b2120, 0x9d2120, 0x9f2121, 0xa02121, 0xa22121, 0xa42121, 0xa62122,
        0xa82122, 0xaa2122, 0xac2123, 0xad2123, 0xaf2223, 0xb02423, 0xb12623, 0xb22722,
        0xb32922, 0xb42b22, 0xb52d22, 0xb62e21, 0xb73021, 0xb83221, 0xb93321, 0xba3520,
        0xbb3720, 0xbc3820, 0xbd3a1f, 0xbd3b1f, 0xbe3d1f, 0xbf3e1e, 0xc0401e, 0xc1411d,
        0xc2421d, 0xc3441d, 0xc4451c, 0xc5471c, 0xc6481b, 0xc7491b, 0xc84b1a, 0xc94c1a,
        0xca4e19, 0xcb4f19, 0xcc5018, 0xcd5218, 0xce5317, 0xcf5416, 0xd05616, 0xd05715,
        0xd15814, 0xd25a13, 0xd35b13, 0xd45c12, 0xd55e11, 0xd65f10, 0xd7600f, 0xd8620e,
        0xd9630c, 0xda640b, 0xdb660a, 0xdc6708, 0xdd6807, 0xde6905, 0xde6b05, 0xde6d05,
        0xdf6f05, 0xdf7105, 0xdf7205, 0xdf7405, 0xdf7604, 0xe07804, 0xe07904, 0xe07b04,
        0xe07d04, 0xe17e04, 0xe18004, 0xe18204, 0xe18304, 0xe18504, 0xe28704, 0xe28804,
        0xe28a04, 0xe28c04, 0xe28d04, 0xe28f04, 0xe39103, 0xe39203, 0xe39403, 0xe39603,
        0xe39703, 0xe39903, 0xe39a03, 0xe49c03, 0xe49e03, 0xe49f03, 0xe4a103, 0xe4a203,
        0xe4a403, 0xe4a603, 0xe4a703, 0xe4a903, 0xe4aa03, 0xe5ac03, 0xe5ad04, 0xe5af04,
        0xe5b104, 0xe5b204, 0xe5b404, 0xe5b504, 0xe5b704, 0xe5b804, 0xe5ba04, 0xe5bb04,
        0xe5bd04, 0xe5bf04, 0xe5c004, 0xe5c204, 0xe5c305, 0xe5c505, 0xe5c605, 0xe5c805,
        0xe5c905, 0xe5cb05, 0xe5cd05, 0xe5ce06, 0xe5d006, 0xe5d106, 0xe5d306, 0xe5d411,
        0xe6d520, 0xe7d62b, 0xe8d734, 0xe9d83c, 0xead943, 0xebda4a, 0xecdb51, 0xeddc57,
        0xeedd5d, 0xefde63, 0xf0df69, 0xf1e06e, 0xf2e174, 0xf3e379, 0xf4e47f, 0xf4e584,
        0xf5e689, 0xf6e78f, 0xf7e894, 0xf7e999, 0xf8ea9e, 0xf9eba3, 0xf9eca8, 0xfaedad,
        0xfaeeb3, 0xfbefb8, 0xfbf1bd, 0xfcf2c2, 0xfcf3c7, 0xfdf4cc, 0xfdf5d1, 0xfdf6d6,
        0xfef7db, 0xfef8e0, 0xfef9e5, 0xfefbeb, 0xfffcf0, 0xfffdf5, 0xfffefa, 0xffffff
    };

    private static final int[] KINDLMANN = {
        0x000000, 0x050004, 0x090008, 0x0d010c, 0x110110, 0x140113, 0x170116, 0x190119,
        0x1b011c, 0x1d011f, 0x1f0222, 0x200225, 0x220228, 0x23022b, 0x24022e, 0x250231,
        0x260234, 0x270336, 0x280339, 0x29033c, 0x2a033e, 0x2b0341, 0x2b0343, 0x2c0346,
        0x2d0348, 0x2d044b, 0x2e044e, 0x2f0450, 0x2f0453, 0x300456, 0x310459, 0x31045c,
        0x32055e, 0x330561, 0x330564, 0x340567, 0x34056a, 0x35056d, 0x35056f, 0x360572,
        0x370675, 0x370678, 0x38067a, 0x39067d, 0x390680, 0x3a0682, 0x3b0685, 0x3c0687,
        0x3d078a, 0x3d078c, 0x3e078f, 0x3f0791, 0x400794, 0x400797, 0x40079b, 0x40089e,
        0x4008a2, 0x3f08a6, 0x3e08ab, 0x3c08b0, 0x3909b6, 0x3509bd, 0x2f09c4, 0x250acd,
        0x130cd5, 0x0d14d3, 0x0a1bd0, 0x0a21cc, 0x0a26c8, 0x092bc4, 0x092fbf, 0x0932bb,
        0x0936b7, 0x0939b3, 0x083caf, 0x083eab, 0x0841a7, 0x0843a3, 0x08459f, 0x08489c,
        0x074a98, 0x074b95, 0x074d92, 0x074f8f, 0x07518c, 0x075389, 0x075486, 0x065684,
        0x065781, 0x06597f, 0x065a7d, 0x065c7b, 0x065d79, 0x065e77, 0x066075, 0x066174,
        0x056272, 0x056470, 0x05656f, 0x05666e, 0x05686c, 0x05696b, 0x056a6a, 0x056b69,
        0x056d68, 0x056e66, 0x056f65, 0x057064, 0x057163, 0x057361, 0x067460, 0x06755f,
        0x06765d, 0x06785c, 0x06795b, 0x067a59, 0x067b58, 0x067c56, 0x067e55, 0x067f53,
        0x068051, 0x068150, 0x06834e, 0x06844d, 0x07854b, 0x068649, 0x078747, 0x078946,
        0x078a44, 0x078b42, 0x078c40, 0x078e3e, 0x078f3c, 0x07903a, 0x079138, 0x079236,
        0x079434, 0x079532, 0x079630, 0x07972e, 0x07982c, 0x079a2a, 0x079b29, 0x089c27,
        0x089d25, 0x089e23, 0x08a022, 0x08a120, 0x08a21f, 0x08a31e, 0x08a41d, 0x08a51c,
        0x08a71b, 0x08a81a, 0x08a91a, 0x08aa1a, 0x08ab19, 0x08ad19, 0x08ae18, 0x09af17,
        0x09b016, 0x09b114, 0x09b312, 0x09b40e, 0x09b50a, 0x0fb609, 0x16b709, 0x1db809,
        0x22b909, 0x28ba09, 0x2dbb09, 0x32bc09, 0x36bd09, 0x3bbe09, 0x40bf09, 0x45bf09,
        0x49c009, 0x4ec109, 0x52c209, 0x57c309, 0x5bc309, 0x60c409, 0x64c509, 0x69c50a,
        0x6dc60a, 0x71c709, 0x76c70a, 0x7ac80a, 0x7fc80a, 0x83c90a, 0x87c90a, 0x8cca0a,
        0x90ca0a, 0x95cb0a, 0x99cb0a, 0x9dcc0a, 0xa2cc0a, 0xa6cc0a, 0xaacd0a, 0xafcd0a,
        0xb3cd0a, 0xb7ce0a, 0xbbce0a, 0xc0ce0a, 0xc4ce0a, 0xc8ce0a, 0xcdcf0a, 0xd1cf0a,
        0xd6cf0a, 0xdacf0a, 0xdfce0b, 0xe4ce0b, 0xe9ce0b, 0xeece0b, 0xf4cd11, 0xf6cd40,
        0xf7ce5b, 0xf8ce6d, 0xf9cf7b, 0xf9d087, 0xfad190, 0xfad299, 0xfad3a0, 0xfbd4a7,
        0xfbd5ad, 0xfbd6b2, 0xfcd7b7, 0xfcd9bb, 0xfcdabf, 0xfcdbc3, 0xfcdcc7, 0xfcdeca,
        0xfddfcd, 0xfde0d0, 0xfde2d3, 0xfde3d6, 0xfde4d9, 0xfde6db, 0xfde7de, 0xfee9e0,
        0xfeeae2, 0xfeebe4, 0xfeede7, 0xfeeee9, 0xfef0eb, 0xfef1ed, 0xfef2ef, 0xfef4f0,
        0xfef5f2, 0xfef7f4, 0xfff8f6, 0xfff9f8, 0xfffbfa, 0xfffcfb, 0xfffefd, 0xffffff
    };
}
