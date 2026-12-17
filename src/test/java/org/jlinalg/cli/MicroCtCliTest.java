/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class MicroCtCliTest {
    @TempDir Path root;

    private Path run(int status,String mode,Path input,String... options) throws Exception {
        Path out=root.resolve("result");
        var list=new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",out.toString()));
        list.addAll(List.of(options));
        var log=new ByteArrayOutputStream();
        try (var output=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int code=MicroCtCli.run(list.toArray(String[]::new),output,output);
            assertEquals(status,code,log.toString(StandardCharsets.UTF_8));
        }
        if (status!=0) {
            String marker=status==3?"SKIP3":"FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files=Files.list(out)) {
                assertTrue(files.noneMatch(p->p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private Path labels(byte... data) throws IOException { return Files.write(root.resolve("labels.u8"),data); }

    private Path density(float... data) throws IOException {
        var buf=ByteBuffer.allocate(data.length*4).order(ByteOrder.LITTLE_ENDIAN);
        for (float value:data) buf.putFloat(value);
        return Files.write(root.resolve("density.f32"),buf.array());
    }

    private static Map<String,Double> metrics(Path out) throws IOException {
        var values=new HashMap<String,Double>();
        var rows=Files.readAllLines(out.resolve("metrics.tsv"));
        for (String row:rows.subList(1,rows.size())) {
            String[] fields=row.split("\t");
            values.put(fields[0],Double.parseDouble(fields[1]));
        }
        return values;
    }

    @Test void cubeTouchesAllEdges() throws Exception {
        byte[] cube=new byte[27];
        Arrays.fill(cube,(byte)1);
        Path out=run(0,"trabecular",labels(cube),"--dims","3,3,3","--voxel-um","5");
        var data=metrics(out);
        assertEquals(3375.0,data.get("BV"));
        assertEquals(1.0,data.get("BV/TV"));
        // The central radius-2 ball covers all 27 centres, including the eight corners.
        assertEquals(20.0,data.get("Tb.Th"));
        assertEquals(50.0,data.get("Tb.N_plate"));
        assertFalse(data.containsKey("Tb.Sp"));
    }

    @Test void thresholdIsInclusiveAndDensityUsesLittleEndian() throws Exception {
        var out=run(0,"trabecular",labels(new byte[]{1,2,1,0}),"--dims","4,1,1","--voxel-um","2",
                "--threshold","400","--density",density(800,400,-30,900).toString());
        var data=metrics(out);
        assertEquals(600.0,data.get("Tb.TMD"));
        assertEquals(390.0,data.get("Tb.BMD"));
        assertEquals(4.0,data.get("Tb.Sp"));
        assertEquals(2.0/3,data.get("BV/TV"));
    }

    @Test void corticalCompartmentsAndConnectedPores() throws Exception {
        byte[] mask={3,1,4, 1,5,1, 1,1,1,   1,1,4, 1,1,1, 5,1,1};
        Path out=run(0,"cortical",labels(mask),"--dims","3,3,2","--voxel-um","10");
        var data=metrics(out);
        assertEquals(4.0/17,data.get("Ct.Po"));
        assertEquals(1.0,data.get("canals"));
        assertEquals(1.0,data.get("lacunae"));
        assertEquals(20.0,data.get("canal_diameter"));
        assertEquals(20/Math.sqrt(Math.PI),data.get("endosteal_equivalent_diameter"),1e-12);
        assertEquals("lacuna\t1\t2\t2000.0\ttrue",Files.readAllLines(out.resolve("objects.tsv")).get(2));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 slices"));
    }

    @Test void ksTiesAreGroupedBeforeComparing() throws Exception {
        Path set=Files.writeString(root.resolve("set"),"type\tvolume_um3\ncanal\t1\ncanal\t2\nlacuna\t4\n");
        var path=run(0,"compare",set,"--other",set.toString(),"--type","canal","--permutations","11");
        assertEquals("canal\t2\t2\t0.0\t11\t1\t11\t1.0",Files.readAllLines(path.resolve("comparison.tsv")).get(1));
    }

    @Test void absentLabels() throws Exception { run(3,"cortical",root.resolve("missing")); }
    @Test void absentCalibration() throws Exception {
        run(3,"cortical",labels((byte)1),"--dims","1,1,1","--voxel-um","1",
                "--density",root.resolve("missing").toString());
    }
    @Test void requiresDensityForThreshold() throws Exception {
        run(2,"cortical",labels((byte)1),"--dims","1,1,1","--voxel-um","1","--threshold","700");
    }
    @Test void invalidDensity() throws Exception {
        run(2,"cortical",labels((byte)1),"--dims","1,1,1","--voxel-um","1",
                "--density",density(Float.NaN).toString());
    }
    @Test void contradictoryLabel() throws Exception {
        run(2,"cortical",labels(new byte[]{1,4}),"--dims","1,2,1","--voxel-um","1","--threshold","400",
                "--density",density(750,600).toString());
    }
    @Test void unknownRadii() throws Exception {
        run(2,"cortical",labels((byte)1),"--dims","1,1,1","--voxel-um","1","--radii","other");
    }
    @ParameterizedTest @ValueSource(strings={"1,1,2","1,0,1","-1,1,1","1,1","1,1,1,1","90000,90000,90000"})
    void shapeMismatch(String dims) throws Exception {
        run(2,"trabecular",labels((byte)1),"--dims",dims,"--voxel-um","5");
    }
    @ParameterizedTest @ValueSource(strings={"0","-1","Infinity","NaN","1e308"})
    void badPitch(String pitch) throws Exception {
        run(2,"trabecular",labels((byte)1),"--dims","1,1,1","--voxel-um",pitch);
    }
    @ParameterizedTest @ValueSource(ints={0,2,3,4,5,255})
    void missingBoneOrUnsupportedLabel(int code) throws Exception {
        run(2,"trabecular",labels((byte)code),"--dims","1,1,1","--voxel-um","5");
    }
}
