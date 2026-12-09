/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.awt.image.BufferedImage;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ImageStudioAcquisitionTest {
    @TempDir Path temp;

    private Path setup() throws Exception {
        Path folder = Files.createDirectory(temp.resolve("renamed-native-folder"));
        Files.writeString(folder.resolve("sample_acq.txt"), """
                FileType=LI-COR Image Studio Acquisition File
                FileVersion=ACQ VERSION 2.0
                ImageId=sample
                ImageName=Test image
                AnalysisType=Shapes
                ChannelNames=Chemi
                ChannelFileNames=channel.tif
                BackgroundMethod=Average
                BackgroundSegments=Top/Bottom
                BackgroundWidth=1
                """);
        Files.writeString(folder.resolve("sample_shape.txt"), """
                Version\t1.0.0
                Type\t_shape
                Acq. Image Id\tsample
                Tag Type\tId\tChannel\tPoint Pairs
                Shape Boundary\t7\tChemi\t5\t4\t3\t1\t3\t1\t1\t4\t1\t4\t3
                Tag Type\tId\tChannel\tName\tShape Version\tShape Type\tShape Quant Type\tPixel Area\tRotation
                Shape Definition\t7\tChemi\tBand A\tLI-COR PAI SHAPE 1.0\t100\t201\t6\t0
                Tag Type\tId\tChannel\tSignal
                Shape Quantification\t7\tChemi\t999999
                """);
        var image = new BufferedImage(6,4,BufferedImage.TYPE_USHORT_GRAY);
        for (int y=0;y<4;y++) for (int x=0;x<6;x++) {
            boolean inside = x>=1 && x<4 && y>=1 && y<3;
            image.getRaster().setSample(x,y,0,inside ? 14 : 2);
        }
        assertTrue(ImageIO.write(image,"TIFF",folder.resolve("channel.tif").toFile()));
        return folder;
    }

    private int run(Path folder,String name,String... options) {
        var args = new ArrayList<>(List.of("acquisition","--directory",folder.toString(),"--out",temp.resolve(name).toString()));
        args.addAll(List.of(options));
        try (var log = new PrintStream(OutputStream.nullOutputStream())) {
            return ImageStudioCli.run(args.toArray(String[]::new),log,log);
        }
    }

    @Test void remeasuresNativeBoundariesIgnoringStoredQuantification() throws Exception {
        var folder = setup();
        assertEquals(0,run(folder,"measured","--encoding","linear"));
        try (var table = IntogenTables.open(temp.resolve("measured/bands.tsv"),List.of("area","signal"))) {
            var row = table.iterator().next();
            assertEquals("7",row.get("band"));
            assertEquals("Test image",row.get("image"));
            assertEquals("6",row.get("area"));
            assertEquals(84.0,Double.parseDouble(row.get("total")));
            assertEquals(2.0,Double.parseDouble(row.get("background")));
            assertEquals(72.0,Double.parseDouble(row.get("signal")));
        }
        assertTrue(Files.readString(temp.resolve("measured/regions.tsv")).contains("Band A"));
        assertTrue(Files.readString(temp.resolve("measured/channels.tsv")).contains("channel.tif"));
    }

    @Test void requiresExplicitEncodingAndMatchingSavedGeometry() throws Exception {
        var folder = setup();
        assertEquals(3,run(folder,"ambiguous"));
        assertTrue(Files.readString(temp.resolve("ambiguous/WARNINGS.md")).contains("--encoding linear"));
        var file = folder.resolve("sample_shape.txt");
        String original = Files.readString(file);
        Files.writeString(file,original.replace("Acq. Image Id\tsample","Acq. Image Id\tother"));
        assertEquals(2,run(folder,"mismatch","--encoding","linear"));
        assertFalse(Files.exists(temp.resolve("mismatch/bands.tsv")));
        Files.writeString(file,original.replace("\t201\t6\t0","\t201\t5\t0"));
        assertEquals(2,run(folder,"area","--encoding","linear"));
    }

    @Test void unsupportedAcquisitionRetainsRecoveryInstructions() throws Exception {
        var folder = setup();
        Path file = folder.resolve("sample_acq.txt");
        Files.writeString(file,Files.readString(file).replace("AnalysisType=Shapes","AnalysisType=Western"));
        assertEquals(3,run(folder,"western","--encoding","linear"));
        assertTrue(Files.readString(temp.resolve("western/WARNINGS.md")).contains("image-studio normalize"));
        assertFalse(Files.exists(temp.resolve("western/bands.tsv")));
    }
}
