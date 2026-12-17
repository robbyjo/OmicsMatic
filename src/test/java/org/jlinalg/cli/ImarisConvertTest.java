/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.List;
import javax.imageio.IIOImage;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.awt.image.BufferedImage.*;
import static org.junit.jupiter.api.Assertions.*;

class ImarisConvertTest {
    @TempDir Path temp;

    Path stack(int... types) throws Exception {
        Path file = temp.resolve("test stack.tif");
        var writer = ImageIO.getImageWritersByFormatName("TIFF").next();
        try (var stream = ImageIO.createImageOutputStream(file.toFile())) {
            writer.setOutput(stream);
            writer.prepareWriteSequence(null);
            for (int i=0; i<types.length; i++) {
                var image = new BufferedImage(2,2,types[i]);
                image.getRaster().setSample(1,1,0,65535-i);
                writer.writeToSequence(new IIOImage(image,null,null),null);
            }
            writer.endWriteSequence();
        } finally {
            writer.dispose();
        }
        return file;
    }

    void reject(int code, Path path, String spacing, String... extra) throws Exception {
        Path dir = temp.resolve("new output");
        var args = new ArrayList<>(List.of("convert","--input",path.toString(),
                "--spacing-um",spacing,"--out",dir.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        String marker = code==3 ? "SKIP3" : "FAIL2";
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,ImarisCli.run(args.toArray(String[]::new),log,log),bytes.toString());
        }
        assertTrue(bytes.toString().contains(marker));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        for (String file : List.of("volume.ims","planes.tsv","writer.log","writer","work"))
            assertFalse(Files.exists(dir.resolve(file)),file);
    }

    @Test void helpRetainsPriorCommands() {
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(0,ImarisCli.run(new String[]{"--help"},out,out));
        }
        for (String op : List.of("convert","export-image","nearest-spots","summarize-distances"))
            assertTrue(bytes.toString().contains("imaris "+op));
    }

    @Test void missingInput() throws Exception {
        reject(3,temp.resolve("missing.tif"),"1,1,1");
    }
    @Test void missingRuntime() throws Exception {
        reject(3,stack(TYPE_USHORT_GRAY,TYPE_USHORT_GRAY),"1,1,1");
    }
    @Test void wrongRuntime() throws Exception {
        var file = stack(TYPE_BYTE_GRAY,TYPE_BYTE_GRAY);
        reject(2,file,"1,1,1","--writer",file.toString(),"--python",temp.resolve("missing").toString());
    }
    @Test void invalidTiff() throws Exception {
        reject(2,Files.writeString(temp.resolve("fake.tif"),"TIFF"),"1,1,1");
    }
    @Test void singlePlane() throws Exception {
        reject(2,stack(TYPE_BYTE_GRAY),"1,1,1");
    }
    @Test void color() throws Exception {
        reject(2,stack(TYPE_3BYTE_BGR,TYPE_3BYTE_BGR),"1,1,1");
    }
    @Test void inconsistentBitDepth() throws Exception {
        reject(2,stack(TYPE_USHORT_GRAY,TYPE_BYTE_GRAY),"1,1,1");
    }
    @Test void incompleteChannels() throws Exception {
        reject(2,stack(TYPE_BYTE_GRAY,TYPE_BYTE_GRAY,TYPE_BYTE_GRAY),"1,1,1","--channels","2","--order","CZ");
    }
    @Test void ambiguousOrder() throws Exception {
        reject(2,stack(TYPE_BYTE_GRAY,TYPE_BYTE_GRAY,TYPE_BYTE_GRAY,TYPE_BYTE_GRAY),"1,1,1","--channels","2");
    }
    @Test void unsupportedAxes() throws Exception {
        reject(2,stack(TYPE_BYTE_GRAY,TYPE_BYTE_GRAY),"1,1,1","--order","TZ");
    }
    @ParameterizedTest
    @ValueSource(strings = {"1,2","1,2,3,4","0,1,2","1,-1,2","1,2,NaN","1,Infinity,1","1,1e40,2"})
    void invalidCalibration(String spacing) throws Exception {
        reject(2,stack(TYPE_BYTE_GRAY,TYPE_BYTE_GRAY),spacing);
    }
    @Test void pageOrderAndUnsignedLittleEndianHash() throws Exception {
        int u = TYPE_USHORT_GRAY;
        var file = stack(u,u,u,u,u,u);
        var cz = ImarisConvert.inspect(file,2,"CZ");
        var zc = ImarisConvert.inspect(file,2,"ZC");
        assertEquals(16,cz.bits());
        assertEquals(3,cz.z());
        assertEquals(3,cz.page(1,1));
        assertEquals(4,zc.page(1,1));
        assertEquals(cz.hashes(),zc.hashes());
        var digest = java.security.MessageDigest.getInstance("SHA-256");
        assertEquals(HexFormat.of().formatHex(digest.digest(new byte[]{0,0,0,0,0,0,-2,-1})),cz.hashes().get(1));
    }
    @Test void noOverwrite() throws Exception {
        var marker = Files.writeString(temp.resolve("volume.ims"),"retained");
        var args = new String[]{"convert","--input","missing.tif","--out",temp.toString()};
        try (var out = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(2,ImarisCli.run(args,out,out));
        }
        assertEquals("retained",Files.readString(marker));
    }
}
