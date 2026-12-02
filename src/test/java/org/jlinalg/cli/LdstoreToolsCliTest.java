/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LdstoreToolsCliTest {
    @TempDir Path dir;

    private static byte[] fixture(int level) {
        int width = new int[]{2,4,8,1}[level];
        ByteBuffer bytes = ByteBuffer.allocate(512).order(ByteOrder.LITTLE_ENDIAN);
        bytes.put("bcor1.1".getBytes(StandardCharsets.US_ASCII)).putLong(0).putInt(150).putInt(4).put((byte)level).putLong(0);
        for (int i = 0; i < 4; i++) {
            bytes.putInt(26).putInt(i).putShort((short)2).put((byte)'v').put((byte)('1' + i));
            bytes.putInt(101 + i).putShort((short)1).put((byte)'2');
            bytes.putInt(1).put((byte)'T').putInt(2).put((byte)'T').put((byte)'G');
        }
        bytes.putLong(24, bytes.position());
        // Unsigned high bytes encode r = -1, -0.5, 0, +0.5, +1 and missing.
        for (int code : new int[]{0,32,64,96,128,208}) {
            for (int j = 1; j < width; j++) bytes.put((byte)0);
            bytes.put((byte)code);
        }
        bytes.putLong(7, bytes.position());
        return Arrays.copyOf(bytes.array(), bytes.position());
    }

    private int run(Path file, String output, String... extra) {
        var args = new ArrayList<>(List.of("ldstore-tools", "--bcor", file.toString(), "--out", dir.resolve(output).toString()));
        args.addAll(List.of(extra));
        return JLinAlgCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void allPrecisionsRetainSignMissingAndAxes() throws Exception {
        for (int i = 0; i < 4; i++) {
            String name = "level" + i;
            Path file = Files.write(dir.resolve(name + ".bcor"), fixture(i));
            assertEquals(0, run(file, name));
            assertEquals(List.of("1.0 -1.0 -0.5 0.0", "-1.0 1.0 0.5 1.0",
                    "-0.5 0.5 1.0 NaN", "0.0 1.0 NaN 1.0"), Files.readAllLines(dir.resolve(name + "/matrix.ld")));
            assertTrue(Files.readString(dir.resolve(name + "/WARNINGS.md")).contains("1 distinct variant pairs"));
            assertEquals("v4\t2\t104\tT\tTG\t3", Files.readAllLines(dir.resolve(name + "/variants.tsv")).get(4));
        }
    }

    @Test void requestedOrderAndSelection() throws Exception {
        Path file = Files.write(dir.resolve("region.bcor"), fixture(2));
        Path list = Files.writeString(dir.resolve("ids"), "v3\nv1\nv2\n");
        assertEquals(0, run(file, "result", "--rsids", list.toString()));
        assertEquals(List.of("1.0 -0.5 0.5","-0.5 1.0 -1.0","0.5 -1.0 1.0"), Files.readAllLines(dir.resolve("result/matrix.ld")));
        assertFalse(Files.exists(dir.resolve("result/WARNINGS.md")));
        assertEquals(2, run(file, "result"));
        int i = 0;
        for (String ids : List.of("", "v1\nv1\n", "unavailable\n")) {
            Files.writeString(list, ids);
            assertEquals(2, run(file, "bad" + i++, "--rsids", list.toString()));
        }
    }

    @Test void badHeaderInvalidPairAndTruncationDoNotPublishMatrix() throws Exception {
        for (int i = 0; i < 5; i++) {
            byte[] data = fixture(3);
            switch (i) {
                case 0 -> data[6] = '0';
                case 1 -> data = Arrays.copyOf(data, data.length - 1);
                case 2 -> data[32] = 15;
                case 3 -> data[data.length - 1] = (byte)255;
                case 4 -> data[23] = 4;
            }
            Path file = Files.write(dir.resolve("invalid" + i + ".bcor"), data);
            assertEquals(2, run(file, "invalid" + i));
            assertTrue(Files.exists(dir.resolve("invalid" + i + "/WARNINGS.md")));
            assertFalse(Files.exists(dir.resolve("invalid" + i + "/matrix.ld")));
        }
    }
}
