/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.pipeline.BgenVariantSource;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class QctoolCliTest {
    @TempDir Path tmp;
    Path input, ids, variants;

    @BeforeEach void data() throws Exception {
        input=tmp.resolve("raw.bgen");
        ids=Files.writeString(tmp.resolve("ids"),"p5 p2\np1\np4\n");
        variants=Files.writeString(tmp.resolve("region.z"),
                "rsid chromosome position allele1 allele2\nrs2 01 200 G C\nrs1 1 100 A G\n");
        BgenLayout2.write(input,List.of("p1","p2","p3","p4","p5"),List.of(
                new BgenLayout2.Variant("v1","rs1","01",100,"A","G"),
                new BgenLayout2.Variant("v2","rs2","01",200,"C","G")),
                "",8,"zlib",false,(i,b) -> {
                    b.add(1,0,0);
                    b.add(0,0,1);
                    b.add(1,0,0);
                    b.add(0,1,0);
                    if (i==1) b.add(Double.NaN,Double.NaN,Double.NaN);
                    else b.add(0,1,0);
                });
    }

    Path invoke(boolean ld,int code,String... args) throws Exception {
        Path dest=Files.createTempDirectory(tmp,"trial").resolve("result");
        List<String> argv=new ArrayList<>(List.of(ld?"from-bgen":"subset","--bgen",input.toString(),
                ld?"--z":"--include",(ld?variants:ids).toString(),"--out",dest.toString()));
        argv.addAll(List.of(args));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            String[] a=argv.toArray(String[]::new);
            int status=ld ? LdstoreToolsCli.run(a,stream,stream) : QctoolCli.run(a,stream,stream);
            assertEquals(code,status,log::toString);
        }
        if (code!=0) {
            assertTrue(log.toString().contains(code==3?"SKIP3":"FAIL2"),log::toString);
            assertFalse(Files.exists(dest.resolve("panel.bgen")));
            assertFalse(Files.exists(dest.resolve("matrix.ld")));
            assertFalse(Files.exists(dest.resolve("variants.tsv")));
            assertFalse(Files.exists(dest.resolve("samples.tsv")));
        }
        return dest;
    }

    @Test void selectionKeepsInputOrderAndProbabilitiesAcrossCodecs() throws Exception {
        for (var codec : List.of("none","zlib","zstd")) {
            Path dest=invoke(false,0,"--compression",codec);
            var src=BgenVariantSource.byRsid(dest.resolve("panel.bgen"),null);
            assertEquals(List.of("p1","p2","p4","p5"),src.metadata().sampleIds());
            assertEquals(src.metadata().sampleIds(),QctoolCli.oxford(dest.resolve("panel.sample")));
            try (var reader=src.open()) {
                var rows=reader.read(2).variants();
                assertArrayEquals(new double[]{0,2,1,1},rows.get(0).dosages());
                assertArrayEquals(new double[]{0,2,1,Double.NaN},rows.get(1).dosages());
            }
        }
    }

    @Test void exactRepeatedDrawAndSizing() throws Exception {
        Path a=invoke(false,0,"--draw","2","--seed","970");
        Files.writeString(ids,"p1\np2\np4\np5\n");
        Path b=invoke(false,0,"--draw","2","--seed","970");
        assertEquals(-1,Files.mismatch(a.resolve("panel.bgen"),b.resolve("panel.bgen")));
        assertEquals(2,QctoolCli.oxford(a.resolve("panel.sample")).size());
        invoke(false,2,"--draw","1");
        invoke(false,2,"--draw","5","--seed","970");
    }

    @Test void strictIdentifiersAndUnavailableInput() throws Exception {
        invoke(false,3,"--sample",tmp.resolve("absent").toString());
        Files.writeString(ids,"p2 p2");
        invoke(false,2);
        Files.writeString(ids,"p3 absent");
        invoke(false,2);
        Files.writeString(ids,"p1");
        Path sample=Files.writeString(tmp.resolve("mismatch.sample"),"ID_1\n0\np2\np1\np3\np4\np5\n");
        invoke(false,2,"--sample",sample.toString());
    }

    @Test void partialOutputsWithheldForDamagedLastBlock() throws Exception {
        try (var f=new RandomAccessFile(input.toFile(),"rw")) { f.setLength(f.length()-1); }
        invoke(false,2);
    }

    @Test void packedPhasedMixedPloidy() throws Exception {
        byte[] raw={3,0,0,0,2,0,1,2,1,2,1,1,3,(byte)0b11010001,0b00001000};
        // Four three-bit probabilities 1,2,3,4. Keep only the two haploid samples.
        byte[] panel=QctoolLayout.filter(raw,3,2,new int[]{0,2});
        assertArrayEquals(new byte[]{2,0,0,0,2,0,1,1,1,1,1,3,33},panel);
        raw[8]=(byte)129;
        assertThrows(IOException.class,()->QctoolLayout.filter(raw,3,2,new int[]{0,2}));
    }

    @Test void multiallelicUnphasedAndInvalidSimplex() throws Exception {
        byte[] raw={2,0,0,0,3,0,1,2,1,2,0,8,11,12,13,14,15,16,17};
        assertArrayEquals(new byte[]{1,0,0,0,3,0,2,2,2,0,8,13,14,15,16,17},
                QctoolLayout.filter(raw,2,3,new int[]{1}));
        raw[12]=(byte)255;
        assertThrows(IOException.class,()->QctoolLayout.filter(raw,2,3,new int[]{1}));
    }

    @Test void matrixInRequestedOrderAlignedToAlleles() throws Exception {
        input=invoke(false,0).resolve("panel.bgen");
        invoke(true,2);
        var dest=invoke(true,0,"--max-missing","0.25","--n-samples","4","--threads","2");
        var line=Files.readAllLines(dest.resolve("matrix.ld"));
        assertEquals(2,line.size());
        assertEquals(-1,Double.parseDouble(line.get(0).split(" ")[1]),1e-14);
        assertEquals(-1,Double.parseDouble(line.get(1).split(" ")[0]),1e-14);
        assertTrue(Files.readAllLines(dest.resolve("variants.tsv")).get(1).startsWith("rs2\t01\t200\tG\tC\t1\ttrue\t1"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("mean"));
        invoke(true,2,"--n-samples","5");
    }

    @Test void missingOrDuplicateVariantIsFatal() throws Exception {
        Files.writeString(variants,"rsid chromosome position allele1 allele2\nrs1 1 100 G A\nrs1 01 100 A G\n");
        invoke(true,2);
        Files.writeString(variants,"rsid chromosome position allele1 allele2\nrs1 1 100 T C\n");
        invoke(true,2);
        Files.delete(variants);
        invoke(true,3);
    }
}
