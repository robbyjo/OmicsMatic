/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SklearnPlsCliTest {
    @TempDir Path dir;

    @Test void joinsResponsesAndAlignsHeldOutPredictorsByName() throws Exception {
        var x=dir.resolve("x.tsv.gz");
        try (var gzip=new GZIPOutputStream(Files.newOutputStream(x))) {
            gzip.write("sample\ta\tb\n01\t0\t1\nNA\t2\t2\ns3\t3\t-1\ns4\t4\t3\ns5\t5\t-2\n".getBytes(StandardCharsets.UTF_8));
        }
        var y=dir.resolve("y.tsv");
        Files.writeString(y,"sample\toutcome\ns5\t15\ns4\t8\nNA\t5\n01\t2\ns3\t10\n");
        var held=dir.resolve("held.tsv");
        Files.writeString(held,"sample\tb\ta\nheld\t4\t7\n");
        Path result=dir.resolve("fit");
        assertEquals(0,run(x,y,result,"--predict",held.toString(),"--reference-version","1.3.2"));
        var preds=Files.readAllLines(result.resolve("predictions.tsv"));
        assertEquals("sample\toutcome",preds.get(0));
        assertEquals("held",preds.get(1).split("\\t")[0]);
        assertEquals(13.0,Double.parseDouble(preds.get(1).split("\\t")[1]),1e-10);
        assertEquals("feature\tVIP",Files.readAllLines(result.resolve("vip.tsv")).get(0));
        assertTrue(Files.readString(result.resolve("x-scores.tsv")).contains("01\t"));
        assertTrue(Files.readString(result.resolve("coefficients.tsv")).startsWith("response\ta\tb"));
        assertTrue(Files.readString(result.resolve("manifest.yaml")).contains("response_sha256"));
    }

    @Test void failsForMismatchedIdsAndSkipsMissingRuntime() throws Exception {
        Path x=dir.resolve("x.tsv"),y=dir.resolve("y.tsv");
        Files.writeString(x,"sample\tx\na\t0\nb\t1\nc\t2\n");
        assertEquals(3,run(x,y,dir.resolve("missing"),"--components","1"));
        Files.writeString(y,"sample\tz\na\t2\nc\t5\nd\t3\n");
        assertEquals(2,run(x,y,dir.resolve("mismatch"),"--components","1"));
        assertTrue(Files.readString(dir.resolve("mismatch/WARNINGS.md")).contains("Missing response sample ID b"));
        assertFalse(Files.exists(dir.resolve("mismatch/predictions.tsv")));
        Files.writeString(y,"sample\tz\na\t2\nb\t3\nc\t5\n");
        assertEquals(3,run(x,y,dir.resolve("python"),"--components","1","--python",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("python/WARNINGS.md")).contains("scikit-learn==1.7.1"));
        assertFalse(Files.exists(dir.resolve("python/aligned-inputs")));
        Files.writeString(dir.resolve("new.tsv"),"sample\twrong\nx\t1\n");
        assertEquals(2,run(x,y,dir.resolve("features"),"--components","1","--predict",dir.resolve("new.tsv").toString()));
    }

    @Test void reportsUndefinedVipWhenResponsesAreConstant() throws Exception {
        Path x=dir.resolve("x.tsv"),y=dir.resolve("y.tsv"),res=dir.resolve("constant");
        Files.writeString(x,"sample\tx\na\t2\nb\t1\nc\t0\n");
        Files.writeString(y,"sample\tz\na\t4\nb\t4\nc\t4\n");
        assertEquals(0,run(x,y,res,"--components","1"));
        assertTrue(Files.readString(res.resolve("vip.tsv")).contains("NaN"));
        assertTrue(Files.readString(res.resolve("WARNINGS.md")).contains("VIP"));
        assertEquals("c\t4.0",Files.readAllLines(res.resolve("predictions.tsv")).get(3));
    }

    private int run(Path x,Path y,Path target,String... opts) {
        var args=new ArrayList<>(List.of("sklearn","pls","--matrix",x.toString(),"--response",y.toString(),
                "--out",target.toString(),"--no-config","--no-log"));
        args.addAll(List.of(opts));
        try (var sink=new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),sink,sink);
        }
    }
}
