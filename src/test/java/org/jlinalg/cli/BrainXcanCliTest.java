/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.pipeline.BgenVariantSource;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BrainXcanCliTest {
    @TempDir Path tmp;
    static final String WEIGHTS = "snpid\ta0\ta1\tchr\tF\tG\nrs7\tG\tA\t1\t2\t0\nrs9\tT\tC\t2\t3\t4\n";

    Path panel(boolean allMissing) throws Exception {
        Path path = tmp.resolve("panel.bgen");
        BgenLayout2.write(path,List.of("i1","i2","i3"),
                List.of(new BgenLayout2.Variant("v1","rs7","01",5,"A","G"),
                        new BgenLayout2.Variant("v2","rs9","chr2",6,"A","G")),
                "",8,"zlib",false,(i,b) -> {
                    if (allMissing) {
                        for (int j=0; j<3; j++) b.add(Double.NaN,Double.NaN,Double.NaN);
                    } else {
                        b.add(1,0,0);
                        b.add(0,0,1);
                        if (i==0) b.add(Double.NaN,Double.NaN,Double.NaN);
                        else b.add(0,1,0);
                    }
                });
        return path;
    }

    Path run(int code, String... args) throws Exception {
        Path dest = Files.createTempDirectory(tmp,"case").resolve("result");
        var argv = new ArrayList<>(List.of(args));
        argv.addAll(List.of("--out",dest.toString()));
        var stream = new ByteArrayOutputStream();
        try (var log = new PrintStream(stream)) {
            assertEquals(code,BrainXcanCli.run(argv.toArray(String[]::new),log,log),stream::toString);
        }
        if (code!=0) {
            assertTrue(stream.toString().contains(code==2 ? "FAIL2":"SKIP3"));
            assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
            for (var name : List.of("results","coverage","predictions","variants"))
                assertFalse(Files.exists(dest.resolve(name+".tsv")));
        }
        return dest;
    }

    @Test void preservesDefaultBgenIdsAndScoresByRsid() throws Exception {
        Path bgen = panel(false);
        try (var reader = new BgenVariantSource(bgen).open()) {
            assertEquals("v1",reader.read(1).variants().get(0).id());
        }
        Path dest = run(0,"score","--bgen",bgen.toString(),"--weights",Files.writeString(tmp.resolve("w"),WEIGHTS).toString(),
                "--features","G,F");
        assertEquals(List.of("indiv\tG\tF","i1\t0.0\t0.0","i2\t8.0\t2.0","i3\t4.0\t1.0"),
                Files.readAllLines(dest.resolve("predictions.tsv")));
        assertTrue(Files.readString(dest.resolve("variants.tsv")).contains("1\trs7\t-1\t1"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("1 missing dosages"));
    }

    @Test void marksUnsupportedTraitsAndExcludesAmbiguity() throws Exception {
        String b = panel(false).toString();
        Path w = Files.writeString(tmp.resolve("w"),WEIGHTS.replace("rs9\tT\tC","rs9\tT\tA"));
        Path dest = run(0,"score","--bgen",b,"--weights",w.toString());
        assertTrue(Files.readString(dest.resolve("predictions.tsv")).contains("i2\t-4.0\tNA"));
        assertTrue(Files.readString(dest.resolve("variants.tsv")).contains("excluded"));
        assertEquals(0,BrainXcanCli.sign("A","G","G","T"));
        assertEquals(-1,BrainXcanCli.sign("A","G","C","T"));
        assertEquals(1,BrainXcanCli.sign("A","G","A","G"));
        assertEquals(0,BrainXcanCli.sign("C","G","C","G"));
    }

    @Test void rejectsInvalidWeightsAndSampleOrder() throws Exception {
        String b = panel(false).toString();
        Path w = tmp.resolve("weights");
        for (String bad : List.of(WEIGHTS+"rs7\tG\tA\tchr1\t2\t0\n",WEIGHTS.replace("\t2\t0","\tNaN\t0"),
                WEIGHTS.replace("rs7","other").replace("rs9","none"))) {
            run(2,"score","--bgen",b,"--weights",Files.writeString(w,bad).toString());
        }
        Files.writeString(w,WEIGHTS);
        run(2,"score","--bgen",b,"--weights",w.toString(),"--features","F,F");
        Path sample = Files.writeString(tmp.resolve("s"),"ID_1 ID_2\n0 0\ni3 i3\ni1 i1\ni2 i2\n");
        run(2,"score","--bgen",b,"--weights",w.toString(),"--sample",sample.toString());
        run(3,"score","--bgen",b,"--weights",tmp.resolve("missing").toString());
    }

    @Test void noImputationWithoutObservedGenotypes() throws Exception {
        run(2,"score","--bgen",panel(true).toString(),"--weights",Files.writeString(tmp.resolve("w"),WEIGHTS).toString());
    }

    @Test void recalculatesTwoSidedTailAndPreservesUnknownIdp() throws Exception {
        Path d = Files.writeString(tmp.resolve("d"),"IDP\tz_brainxcan\nx\t-4\ny\t0\n");
        Path f = Files.writeString(tmp.resolve("f"),"IDP\tphi\nx\t0.03\n");
        Path out = run(0,"calibrate","--input",d.toString(),"--phi",f.toString(),"--n","200","--h2","0.5");
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(0.0455002638963584,Double.parseDouble(rows.get(1).split("\t")[5]),1e-14);
        assertEquals("y\t0.0\tNA\tNA\tNA\tNA",rows.get(2));
        run(2,"calibrate","--input",d.toString(),"--phi",f.toString(),"--n","200","--h2","1.1");
        Files.writeString(f,"IDP\tphi\nx\t0.03\nx\t0.01\n");
        run(2,"calibrate","--input",d.toString(),"--phi",f.toString(),"--n","200","--h2","0.5");
    }
}
